#include <stdint.h>
#include "duplicate.h"
#include <vector>
#include <algorithm>
#include "overlapanalysis.h"
#include <memory.h>
#include <math.h>
#include "util.h"
#include <thread>
#include <chrono>
#include <new>

const int PRIME_ARRAY_LEN = 1<<9;
static uint64 seqHashVal(unsigned char c);

Duplicate::Duplicate(Options* opt, bool deterministicPE) {
    mOptions = opt;

    // 1G mem required
    mBufLenInBytes = 1L <<29;
    mBufNum = 2;

    // the memory usage increases as the accuracy level increases
    // level 1: 1G
    // level 2: 2G
    // level 3: 4G
    // level 4: 8G
    // level 5: 16G
    // level 6: 32G
    switch(mOptions->duplicate.accuracyLevel) {
        case 1:
            break;
        case 2:
            mBufLenInBytes *= 2;
            break;
        case 3:
            mBufLenInBytes *= 2;
            mBufNum *= 2;
            break;
        case 4:
            mBufLenInBytes *= 4;
            mBufNum *= 2;
            break;
        case 5:
            mBufLenInBytes *= 8;
            mBufNum *= 2;
            break;
        case 6:
            mBufLenInBytes *= 8;
            mBufNum *= 4;
            break;
        default:
            break;
    }

    mOffsetMask = PRIME_ARRAY_LEN * mBufNum - 1;

    mBufLenInBits = mBufLenInBytes << 3;
    // candidate: deterministic PE mode never uses the shared Bloom buffer
    bool detEligible = deterministicPE && mBufNum == 2 && mBufLenInBits == (1ULL << 32) && !mOptions->duplicate.dedup;
    mDupBuf = NULL;
    if (!detEligible) {
    mDupBuf = new atomic_uchar[mBufLenInBytes * mBufNum];
    if(!mDupBuf) {
        error_exit("Out of memory, failed to allocate " + to_string(mBufLenInBytes * mBufNum) + " bytes buffer for duplication analysis, please reduce the dup_accuracy_level and try again.");
    }
    memset(mDupBuf, 0, sizeof(atomic_uchar) * mBufLenInBytes * mBufNum);
    }

    mPrimeArrays = new uint64[mBufNum * PRIME_ARRAY_LEN];
    memset(mPrimeArrays, 0, sizeof(uint64) * mBufNum * PRIME_ARRAY_LEN);
    initPrimeArrays();

    mFast = (mBufNum == 2 && mBufLenInBits == (1ULL << 32));
    mDeterministic = mFast && detEligible;
    mPackCap = 1L << 22;   // end-replay (D2) capacity: up to ~4.2 billion reads/pairs
    if (getenv("FASTP_D3_TEST_CAP")) mPackCap = atol(getenv("FASTP_D3_TEST_CAP"));   // test hook: small capacity
    mPackDir = NULL; mPackCount = NULL; mChunks = NULL;
    if (mFast && detEligible) {   // only the deterministic mode uses the pack tables
        mPackDir = (uint32**)calloc(mPackCap, sizeof(uint32*));
        mPackCount = (int*)calloc(mPackCap, sizeof(int));
        if (!mPackDir || !mPackCount)
            error_exit("Out of memory, failed to allocate the duplication pack tables");
        try { mChunks = new std::atomic<D3Slot*>[D3_MAX_CHUNKS](); }
        catch (const std::bad_alloc&) { error_exit("Out of memory, failed to allocate the duplication pack directory"); }
    }
    mMaxPack = -1;
    mNS = (mDeterministic && getenv("FASTP_DISABLE_D2") == NULL) ? mOptions->thread : 0;
    // D3: stream after this many stored reads/pairs (FASTP_D3_AFTER overrides; FASTP_DISABLE_D3 keeps the end replay).
    // F17: default 2^20. Below it the run keeps the end replay, whose storage is about 12-14 bytes per read/pair
    // (about 14 MiB at the switch) instead of 1 GiB of tables, and skips the table setup that dominated small runs
    // (r7: about 0.04 s of a 0.06 s one-read run). The switch is exact at any point (README "Exactness argument").
    mStreamAfter = getenv("FASTP_DISABLE_D3") ? -1 : (getenv("FASTP_D3_AFTER") ? atol(getenv("FASTP_D3_AFTER")) : (1L << 20));
    mStream = false; mStored = 0; mBits = NULL; mNextApply = 0; mStreamTotal = 0; mStreamDups = 0;
    mTablesReady = false; mZeroNext = 0; mZeroDone = 0; mBpBase = 0;
    mBackpressure = !mOptions->split.enabled && getenv("FASTP_DISABLE_D3_BP") == NULL;
    mMaxAhead = getenv("FASTP_D3_MAX_AHEAD") ? atol(getenv("FASTP_D3_MAX_AHEAD")) : 256;
    if (mMaxAhead < 2) mMaxAhead = 2;
    mNextApplyA = 0;
    mStatMaxAhead = 0; mStatWaits = 0; mStatWaitNs = 0; mStatApplyNs = 0; mStatDrains = 0; mStatApplied = 0;
    mStatTailPacks = 0; mStatTailNs = 0;
    mTestDelayPack = -1; mTestDelayMs = 0; mTestPrepubPack = -1; mTestPrepubMs = 0;
    if (getenv("FASTP_D3_TEST_PREPUB")) sscanf(getenv("FASTP_D3_TEST_PREPUB"), "%ld:%d", &mTestPrepubPack, &mTestPrepubMs);
    if (getenv("FASTP_D3_TEST_DELAY")) sscanf(getenv("FASTP_D3_TEST_DELAY"), "%ld:%d", &mTestDelayPack, &mTestDelayMs);
    // F16 r5: the two 2^32-bit tables are allocated and zeroed here, before any worker starts, as stock fastp zeroes its
    // Bloom buffer in this constructor (same 1 GiB). Zeroing up front keeps 65,536 first-touch page faults out of the
    // in-order applier, whose stalls otherwise let packs run about 1,000 ahead and fill the writer's reorder ring.
    // The zeroing is split over mOptions->thread threads that are joined before returning.
    // F17: only when streaming starts with the first pack (FASTP_D3_AFTER=0, a test mode). With the default threshold
    // the tables are made at the switch and zeroed cooperatively by the workers (helpZero) before any pack is applied.
    if (mDeterministic && mStreamAfter == 0) {
        const size_t TB = (size_t)1 << 30;
        mBits = (uint8*)malloc(TB);
        if (!mBits) error_exit("Out of memory, failed to allocate the 1 GB duplication tables");
        const int nt = std::max(1, std::min(mOptions->thread, 16));
        std::vector<std::thread> zt;
        for (int t = 1; t < nt; t++) zt.emplace_back([this, t, nt, TB]() { memset(mBits + TB * t / nt, 0, TB * (t + 1) / nt - TB * t / nt); });
        memset(mBits, 0, TB / nt);
        for (auto& x : zt) x.join();
        mZeroNext = D3_ZERO_CHUNKS; mZeroDone = D3_ZERO_CHUNKS;
        mTablesReady = true;   // the joins above order every memset before any worker starts
    }
    mPackOffset = NULL; mFlag0 = NULL; mFlag1 = NULL; mTotalPairs = 0;
    mDetDups = 0; mBarCount = 0; mBarGen = 0;
    if (mFast) {
        for (int i = 0; i < 256; i++) mLut[i] = (uint8)seqHashVal((unsigned char)i);
        const int maxL = 1 << 16;
        mP0.resize(maxL); mP1.resize(maxL); mC0.resize(maxL + 1); mC1.resize(maxL + 1);
        mC0[0] = mC1[0] = 0;
        for (int p = 0; p < maxL; p++) {
            mP0[p] = (uint32)mPrimeArrays[((uint64)p * mBufNum + 0) & mOffsetMask];
            mP1[p] = (uint32)mPrimeArrays[((uint64)p * mBufNum + 1) & mOffsetMask];
            mC0[p + 1] = mC0[p] + mP0[p] * (uint32)p;
            mC1[p + 1] = mC1[p] + mP1[p] * (uint32)p;
        }
    }

    mTotalReads = 0;
    mDupReads = 0;
}

void Duplicate::initPrimeArrays() {
    uint64 number = 10000;
    uint64 count = 0;
    while(count < mBufNum * PRIME_ARRAY_LEN) {
        number++;
        bool isPrime = true;
        for(uint64 i=2; i<=sqrt(number); i++) {
            if(number%i == 0) {
                isPrime = false;
                break;
            }
        }
        if(isPrime) {
            mPrimeArrays[count] = number;
            count++;
            number += 10000;
        }
    }
}

Duplicate::~Duplicate(){
    // Every stored block is owned by its slot (mPackDir holds copies of the same pointers for the end replay).
    if (mChunks) {
        for (long c = 0; c < D3_MAX_CHUNKS; c++) {
            D3Slot* ch = mChunks[c].load();
            if (!ch) continue;
            for (long i = 0; i < (1L << D3_CH_BITS); i++) delete[] ch[i].blk.load();
            delete[] ch;
        }
        delete[] mChunks;
    }
    free(mPackDir); free(mPackCount); free(mBits);
    delete[] mPackOffset; delete[] mFlag0; delete[] mFlag1;
    delete[] mDupBuf;
    delete[] mPrimeArrays;
}

// Branchless base-to-hash-value lookup (A=7, T=222, C=74, G=31, else=13)
static const uint64 SEQ_HASH_VAL[256] = {
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x00-0x0F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x10-0x1F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x20-0x2F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x30-0x3F
    13, 7,13,74,13,13,13,31,13,13,13,13,13,13,13,13, // 0x40-0x4F: A=7, C=74, G=31
    13,13,13,13,222,13,13,13,13,13,13,13,13,13,13,13, // 0x50-0x5F: T=222
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x60-0x6F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x70-0x7F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x80-0x8F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0x90-0x9F
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xA0-0xAF
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xB0-0xBF
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xC0-0xCF
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xD0-0xDF
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xE0-0xEF
    13,13,13,13,13,13,13,13,13,13,13,13,13,13,13,13, // 0xF0-0xFF
};

static uint64 seqHashVal(unsigned char c) { return SEQ_HASH_VAL[c]; }

void Duplicate::seq2intvector(const char* data, int len, uint64* output, int posOffset) {
    for(int p=0; p<len; p++) {
        uint64 base = SEQ_HASH_VAL[static_cast<unsigned char>(data[p])];
        for(int i=0; i<mBufNum; i++) {
            int offset = (p+posOffset)*mBufNum + i;
            offset &= mOffsetMask;
            output[i] += mPrimeArrays[offset] * (base + (p+posOffset));
        }
    }
}

#if defined(__aarch64__)
#include <arm_neon.h>
#endif
void Duplicate::dotFast(const char* s, int len, int off, uint32& a0, uint32& a1) {
    const uint32* P0 = &mP0[off];
    const uint32* P1 = &mP1[off];
    uint32 r0 = 0, r1 = 0;
    int p = 0;
#if defined(__aarch64__)
    // v(c) via table lookup (bytes >= 128 map to 13, like the original SEQ_HASH_VAL table)
    uint8x16x4_t tlo = {{vld1q_u8(mLut), vld1q_u8(mLut + 16), vld1q_u8(mLut + 32), vld1q_u8(mLut + 48)}};
    uint8x16x4_t thi = {{vld1q_u8(mLut + 64), vld1q_u8(mLut + 80), vld1q_u8(mLut + 96), vld1q_u8(mLut + 112)}};
    uint32x4_t s0 = vdupq_n_u32(0), s1 = vdupq_n_u32(0);
    for (; p + 16 <= len; p += 16) {
        uint8x16_t c = vld1q_u8((const uint8_t*)s + p);
        uint8x16_t v = vorrq_u8(vqtbl4q_u8(tlo, c), vqtbl4q_u8(thi, vsubq_u8(c, vdupq_n_u8(64))));
        v = vbslq_u8(vcgeq_u8(c, vdupq_n_u8(128)), vdupq_n_u8(mLut[200]), v);
        uint16x8_t vl = vmovl_u8(vget_low_u8(v)), vh = vmovl_u8(vget_high_u8(v));
        uint32x4_t w0 = vmovl_u16(vget_low_u16(vl)), w1 = vmovl_u16(vget_high_u16(vl));
        uint32x4_t w2 = vmovl_u16(vget_low_u16(vh)), w3 = vmovl_u16(vget_high_u16(vh));
        s0 = vmlaq_u32(s0, w0, vld1q_u32(P0 + p)); s0 = vmlaq_u32(s0, w1, vld1q_u32(P0 + p + 4));
        s0 = vmlaq_u32(s0, w2, vld1q_u32(P0 + p + 8)); s0 = vmlaq_u32(s0, w3, vld1q_u32(P0 + p + 12));
        s1 = vmlaq_u32(s1, w0, vld1q_u32(P1 + p)); s1 = vmlaq_u32(s1, w1, vld1q_u32(P1 + p + 4));
        s1 = vmlaq_u32(s1, w2, vld1q_u32(P1 + p + 8)); s1 = vmlaq_u32(s1, w3, vld1q_u32(P1 + p + 12));
    }
    r0 = vaddvq_u32(s0); r1 = vaddvq_u32(s1);
#endif
    for (; p < len; p++) { uint32 v = mLut[(unsigned char)s[p]]; r0 += P0[p] * v; r1 += P1[p] * v; }
    a0 += r0; a1 += r1;
}

void Duplicate::hashPairFast(Read* r1, Read* r2, uint32* h0, uint32* h1) {
    hashPairFastRaw(r1->mSeq->c_str(), r1->length(), r2->mSeq->c_str(), r2->length(), h0, h1);
}

// F1: the unchanged body of hashPairFast on the sequences' bytes and lengths
void Duplicate::hashPairFastRaw(const char* s1, int l1, const char* s2, int l2, uint32* h0, uint32* h1) {
    if ((long)l1 + l2 > (1 << 16) - 1) {   // beyond precomputed tables: exact original arithmetic
        uint64 positions[8] = {0};
        seq2intvector(s1, l1, positions);
        seq2intvector(s2, l2, positions, l1);
        *h0 = (uint32)positions[0]; *h1 = (uint32)positions[1];
        return;
    }
    uint32 a0 = mC0[l1 + l2], a1 = mC1[l1 + l2];
    dotFast(s1, l1, 0, a0, a1);
    dotFast(s2, l2, l1, a0, a1);
    *h0 = a0; *h1 = a1;
}

void Duplicate::hashReadFast(Read* r, uint32* h0, uint32* h1) {
    hashReadFastRaw(r->mSeq->c_str(), r->length(), h0, h1);
}

// F22: the unchanged body of hashReadFast on the sequence's bytes and length
void Duplicate::hashReadFastRaw(const char* s, int l, uint32* h0, uint32* h1) {
    if (l > (1 << 16) - 1) {
        uint64 positions[8] = {0};
        seq2intvector(s, l, positions);
        *h0 = (uint32)positions[0]; *h1 = (uint32)positions[1];
        return;
    }
    uint32 a0 = mC0[l], a1 = mC1[l];
    dotFast(s, l, 0, a0, a1);
    *h0 = a0; *h1 = a1;
}

// D2 pack block layout (uint32 words): off[2 * (NS + 1)] | val[2 * count] | idx[2 * count] (uint16)
// Buffer b's entries owned by shard s are val/idx[off[b * (NS + 1) + s] .. off[b * (NS + 1) + s + 1]), with
// idx the pair's index inside the pack, in increasing pair order (stable scatter), and the same shard map as
// endPhase: s = (v * NS) >> 32. Scanning packs in order and, within a pack, its entries for (b, s) in order
// visits exactly the owned (index, value) sequence that the unpartitioned scan visits.
static inline size_t d2Words(int ns, int count) { return 2 * (size_t)(ns + 1) + 2 * (size_t)count + ((size_t)count + 1); }
void Duplicate::storePack(long k, uint32* h, int count) {
    if (k < 0)
        error_exit("deterministic duplication: pack index out of range");
    if (k == mTestDelayPack && mTestDelayMs > 0)
        std::this_thread::sleep_for(std::chrono::milliseconds(mTestDelayMs));
    bool stream = mStream.load(std::memory_order_acquire);
    if (!stream && mStreamAfter >= 0 && mStored.fetch_add(count) + count > mStreamAfter) {
        enterStream();
        stream = true;
    }
    uint8 fmt = 2;
    if (!stream && mNS > 0) {
        fmt = 1;
        if (count > 65535) error_exit("deterministic duplication: pack too large for D2");
        const int NS = mNS;
        uint32* blk = new uint32[d2Words(NS, count)];
        uint32* off = blk; uint32* val = blk + 2 * (NS + 1); uint16* idx = (uint16*)(val + 2 * (size_t)count);
        std::vector<uint32> pos(2 * (NS + 1), 0);
        for (int b = 0; b < 2; b++) {
            const uint32* hv = h + (b == 0 ? 0 : count);
            uint32* cnt = &pos[b * (NS + 1)];
            for (int p = 0; p < count; p++) cnt[(((uint64)hv[p] * NS) >> 32) + 1]++;
            cnt[0] = (uint32)(b == 0 ? 0 : count);
            for (int sh = 0; sh < NS; sh++) cnt[sh + 1] += cnt[sh];
            for (int sh = 0; sh <= NS; sh++) off[b * (NS + 1) + sh] = cnt[sh];
            for (int p = 0; p < count; p++) {
                const uint32 v = hv[p]; const uint32 q = cnt[((uint64)v * NS) >> 32]++;
                val[q] = v; idx[q] = (uint16)p;
            }
        }
        delete[] h;
        h = blk;
    }
    if (k < mPackCap) {           // end-replay tables (used only if streaming never starts)
        mPackDir[k] = h;
        mPackCount[k] = count;
    } else if (!stream)
        error_exit("deterministic duplication: pack index out of range for the end replay");
    long cur = mMaxPack.load();
    while (k > cur && !mMaxPack.compare_exchange_weak(cur, k)) {}
    D3Slot* sl = slot(k);
    sl->count = count;
    sl->fmt = fmt;
    if (k == mTestPrepubPack && mTestPrepubMs > 0)
        std::this_thread::sleep_for(std::chrono::milliseconds(mTestPrepubMs));
    sl->blk.store(h, std::memory_order_release);   // publishes count, format and block to the applier
    // Liveness (Codex 2026-11-26): streaming may have started after this pack chose its format. Re-read the mode after
    // publishing, so a late D2-format publisher still drives the drain; otherwise a worker waiting on this pack's
    // ordinal could wait forever while this one reaches the end-phase barrier.
    if (!stream && mStream.load(std::memory_order_acquire))
        stream = true;
    if (stream) {
        streamDrain();
        const long ahead = k - mNextApplyA.load(std::memory_order_acquire);   // statistic: includes the pre-switch backlog
        // F17: backpressure counts from the switch point. Packs stored before the switch (at most the threshold's worth,
        // ~14 MiB of D2 blocks) are already in memory; holding every worker while one thread applies them stalled the
        // pipeline (dev-DRR013828: 20 waits, 1.19 s of worker time). The oldest unapplied pack still never waits:
        // waiting needs k > max(next, base) + maxAhead/2 >= next.
        auto behind = [&]() { return k - std::max(mNextApplyA.load(std::memory_order_acquire), mBpBase.load(std::memory_order_acquire)); };
        long m = mStatMaxAhead.load(std::memory_order_relaxed);
        while (ahead > m && !mStatMaxAhead.compare_exchange_weak(m, ahead)) {}
        if (mBackpressure && behind() > mMaxAhead) {
            // The oldest unapplied pack is held by a worker that never waits here (its pack is not ahead of itself),
            // and packs are dealt or claimed in order, so the gap closes. Timed waits make missed wake-ups harmless.
            const auto t0 = std::chrono::steady_clock::now();
            mStatWaits++;
            std::unique_lock<std::mutex> lk(mWaitMtx);
            while (behind() > mMaxAhead / 2) {
                // the waiter also drives the drain, so progress never depends on another store happening to drain
                lk.unlock();
                streamDrain();
                lk.lock();
                if (behind() <= mMaxAhead / 2) break;
                mWaitCV.wait_for(lk, std::chrono::milliseconds(5));
            }
            mStatWaitNs += (long)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
        }
    }
}

Duplicate::D3Slot* Duplicate::slotIfAny(long k) {
    const long c = k >> D3_CH_BITS;
    if (k < 0 || c >= D3_MAX_CHUNKS) return NULL;
    D3Slot* ch = mChunks[c].load(std::memory_order_acquire);
    return ch ? ch + (k & ((1L << D3_CH_BITS) - 1)) : NULL;
}

Duplicate::D3Slot* Duplicate::slot(long k) {
    const long c = k >> D3_CH_BITS;
    if (c >= D3_MAX_CHUNKS)
        error_exit("deterministic duplication: pack index out of range");
    D3Slot* ch = mChunks[c].load(std::memory_order_acquire);
    if (!ch) {
        std::lock_guard<std::mutex> lk(mChunkMtx);
        ch = mChunks[c].load(std::memory_order_relaxed);
        if (!ch) {
            try { ch = new D3Slot[1L << D3_CH_BITS](); }   // value-initialized: null blocks, zero counts
            catch (const std::bad_alloc&) { error_exit("Out of memory, failed to allocate a duplication pack chunk"); }
            mChunks[c].store(ch, std::memory_order_release);
        }
    }
    return ch + (k & ((1L << D3_CH_BITS) - 1));
}

void Duplicate::enterStream() {
    {
        std::lock_guard<std::mutex> lk(mApplyMtx);
        if (mStream.load(std::memory_order_relaxed))
            return;                                  // another worker switched first
        mBpBase.store(mMaxPack.load() + 1, std::memory_order_release);   // F17: backpressure counts from here
        if (!mBits) {   // F17: allocated here, zeroed by helpZero() before any pack is applied
            mBits = (uint8*)malloc((size_t)1 << 30);
            if (!mBits) error_exit("Out of memory, failed to allocate the 1 GB duplication tables");
        }
        mStream.store(true, std::memory_order_release);   // publishes mBits to every thread that acquires mStream
    }
    helpZero();
}

// F17: zero unclaimed 8 MiB chunks of the tables. Each finished chunk is counted with an acq_rel RMW on mZeroDone, so
// the thread that counts the last chunk has every memset ordered before its release store of mTablesReady; appliers
// acquire mTablesReady before touching the tables. Called only after mStream was acquired as true (mBits is set).
bool Duplicate::helpZero() {
    if (mTablesReady.load(std::memory_order_acquire))
        return true;
    const size_t CH = ((size_t)1 << 30) / D3_ZERO_CHUNKS;
    for (long c; (c = mZeroNext.fetch_add(1, std::memory_order_relaxed)) < D3_ZERO_CHUNKS; ) {
        memset(mBits + (size_t)c * CH, 0, CH);
        if (mZeroDone.fetch_add(1, std::memory_order_acq_rel) + 1 == D3_ZERO_CHUNKS) {
            mTablesReady.store(true, std::memory_order_release);
            if (mBackpressure) {
                std::lock_guard<std::mutex> lk(mWaitMtx);
                mWaitCV.notify_all();
            }
        }
    }
    return mTablesReady.load(std::memory_order_acquire);
}

// Applies pack k to the tables in input order. Plain packs: reads in order. D2 blocks: per buffer, entries in shard
// order; equal values always share a shard and keep increasing read order there (stable scatter), and distinct values
// do not interact, so every flag equals the in-order one. A read is a duplicate iff both of its bits were already set.
uint64 Duplicate::applyPackLocked(const uint32* blk, int count, int fmt) {
    uint8* b0 = mBits;
    uint8* b1 = mBits + ((size_t)1 << 29);
    uint64 dups = 0;
    if (fmt == 2) {
        const uint32* h0 = blk;
        const uint32* h1 = blk + count;
        const int D = 16;
        for (int p = 0; p < count; p++) {
            if (p + D < count) {
                __builtin_prefetch((const void*)(b0 + (h0[p + D] >> 3)), 1, 0);
                __builtin_prefetch((const void*)(b1 + (h1[p + D] >> 3)), 1, 0);
            }
            const uint32 a = h0[p], b = h1[p];
            const uint8 m0 = (uint8)(1u << (a & 7)), m1 = (uint8)(1u << (b & 7));
            const uint8 x0 = b0[a >> 3], x1 = b1[b >> 3];
            b0[a >> 3] = (uint8)(x0 | m0);
            b1[b >> 3] = (uint8)(x1 | m1);
            dups += (uint64)(((x0 & m0) != 0) & ((x1 & m1) != 0));
        }
    } else if (fmt == 1) {
        const int NS = mNS;
        const uint32* off = blk;
        const uint32* val = blk + 2 * (NS + 1);
        const uint16* idx = (const uint16*)(val + 2 * (size_t)count);
        std::vector<uint8> f(2 * (size_t)count + 1, 0);
        for (int buf = 0; buf < 2; buf++) {
            uint8* bits = buf == 0 ? b0 : b1;
            uint8* fl = &f[(size_t)buf * count];
            for (uint32 i = off[buf * (NS + 1)], e = off[buf * (NS + 1) + NS]; i < e; i++) {
                const uint32 v = val[i];
                const uint8 m = (uint8)(1u << (v & 7));
                fl[idx[i]] = (bits[v >> 3] & m) != 0;
                bits[v >> 3] |= m;
            }
        }
        for (int p = 0; p < count; p++) dups += (uint64)(f[p] & f[(size_t)count + p]);
    } else
        error_exit("deterministic duplication: unknown pack format");
    return dups;
}

// Applies every pack that is next in input order and already stored. Whoever holds the lock applies; a pack stored
// while another thread applies is picked up by that thread's re-check, by the next store, or at the end phase.
void Duplicate::streamDrain() {
    // F17: no pack is applied before the tables are zero. A caller that finds chunks left zeroes them first; if others
    // are still zeroing, it returns, and the thread that finishes the last chunk (or the next store/drain, or a waiting
    // worker's next pass, or the end phase) applies.
    if (!helpZero())
        return;
    for (;;) {
        if (!mApplyMtx.try_lock())
            return;
        const auto t0 = std::chrono::steady_clock::now();
        const long start = mNextApply;
        long k = start;
        for (;;) {
            D3Slot* sl = slotIfAny(k);
            uint32* blk = sl ? sl->blk.load(std::memory_order_acquire) : NULL;
            if (!blk) break;
            mStreamDups += applyPackLocked(blk, sl->count, sl->fmt);
            mStreamTotal += (uint64)sl->count;
            sl->blk.store(NULL, std::memory_order_relaxed);
            if (k < mPackCap) mPackDir[k] = NULL;
            delete[] blk;
            k++;
        }
        mNextApply = k;
        mNextApplyA.store(k, std::memory_order_release);
        if (k != start) {
            mStatDrains++;
            mStatApplied += k - start;
            mStatApplyNs += (long)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
        }
        mApplyMtx.unlock();
        if (k != start && mBackpressure)
            mWaitCV.notify_all();
        D3Slot* sl = slotIfAny(k);
        if (!(sl && sl->blk.load(std::memory_order_acquire)))
            return;
    }
}

void Duplicate::barrier(int n) {
    std::unique_lock<std::mutex> lk(mBarMtx);
    long gen = mBarGen;
    if (++mBarCount == n) { mBarCount = 0; mBarGen++; mBarCV.notify_all(); return; }
    while (gen == mBarGen) mBarCV.wait(lk);
}

void Duplicate::endPhase(int shard, int nshards) {
    if (mNS > 0 && nshards != mNS)
        error_exit("deterministic duplication: shard count differs from the D2 partition");
    // phase 1 (shard 0): prefix offsets and flag arrays, in input (pack) order
    barrier(nshards);
    if (mStream.load(std::memory_order_acquire)) {
        // D3: every store has returned (barrier above), so all remaining packs are applied here in order.
        // Packs never stored (count 0) are skipped, as the end replay below skips them.
        if (shard == 0) {
            // F17: every store has returned, so no chunk is in progress elsewhere; zero any that are left
            while (!helpZero())
                std::this_thread::yield();
            std::lock_guard<std::mutex> lk(mApplyMtx);
            const auto t0 = std::chrono::steady_clock::now();
            const long np = mMaxPack.load() + 1;
            for (long k = mNextApply; k < np; k++) {
                D3Slot* sl = slotIfAny(k);
                uint32* blk = sl ? sl->blk.load(std::memory_order_acquire) : NULL;
                if (!blk) {
                    if (sl && sl->count != 0) error_exit("deterministic duplication: missing pack hashes");
                    continue;   // never stored (e.g. a stopped --split worker's pack), as the end replay skips it
                }
                mStreamDups += applyPackLocked(blk, sl->count, sl->fmt);
                mStreamTotal += (uint64)sl->count;
                sl->blk.store(NULL, std::memory_order_relaxed);
                if (k < mPackCap) mPackDir[k] = NULL;
                delete[] blk;
                mStatTailPacks++;
            }
            mNextApply = np;
            mNextApplyA.store(np, std::memory_order_release);
            mStatTailNs = (long)std::chrono::duration_cast<std::chrono::nanoseconds>(std::chrono::steady_clock::now() - t0).count();
            mTotalReads = (unsigned long)mStreamTotal;
            mDupReads = (unsigned long)mStreamDups;
            if (getenv("FASTP_DEBUG_DUP"))
                fprintf(stderr, "DETDUP(D3) pairs=%llu dups=%llu maxAhead=%ld waits=%ld waitMs=%.1f drains=%ld applied=%ld "
                        "applyMs=%.1f tailPacks=%ld tailMs=%.2f bp=%d\n",
                        (unsigned long long)mStreamTotal, (unsigned long long)mStreamDups, mStatMaxAhead.load(),
                        mStatWaits.load(), mStatWaitNs.load() / 1e6, mStatDrains.load(), mStatApplied.load(),
                        mStatApplyNs.load() / 1e6, mStatTailPacks, mStatTailNs / 1e6, (int)mBackpressure);
        }
        barrier(nshards);
        return;
    }
    if (shard == 0) {
        long np = mMaxPack.load() + 1;
        mPackOffset = new long[np + 1];
        mPackOffset[0] = 0;
        for (long k = 0; k < np; k++) {
            if (!mPackDir[k] && mPackCount[k] != 0)
                error_exit("deterministic duplication: missing pack hashes");
            mPackOffset[k + 1] = mPackOffset[k] + mPackCount[k];
        }
        mTotalPairs = mPackOffset[np];
        mFlag0 = new uint8[mTotalPairs + 1];
        mFlag1 = new uint8[mTotalPairs + 1];
    }
    barrier(nshards);
    // phase 2: this shard owns hash values v with (v * nshards) >> 32 == shard, for both buffers
    long np = mMaxPack.load() + 1;
    uint64 lo = ((uint64)shard << 32) / nshards;
    uint64 hi = ((uint64)(shard + 1) << 32) / nshards;
    uint64 bits = hi - lo;
    // D1: a flag is set iff an earlier pair (input order) had the same value, so only the order among
    // equal values matters. The owned (index, value) entries are stably partitioned by value range in
    // input order, and each range is replayed with a small cache-resident bitmap. Every flag equals the
    // one the input-order replay below produces. Falls back to that replay for >= 2^32 pairs.
    if (mTotalPairs < (1L << 32) && !getenv("FASTP_DISABLE_D1")) {
        const int CS = 22;                                   // 4 Mi values (512 KiB bitmap) per range
        const uint64 cmask = ((uint64)1 << CS) - 1;
        const uint64 nch = ((bits + 16) >> CS) + 1;
        std::vector<uint64> start(nch + 1);
        std::vector<uint64> ent;
        std::vector<uint8> bmc(((size_t)1 << CS) / 8 + 1, 0);
        for (int buf = 0; buf < 2; buf++) {
            uint8* flag = buf == 0 ? mFlag0 : mFlag1;
            std::fill(start.begin(), start.end(), 0);
            for (long k = 0; k < np; k++) {
                if (mNS > 0) {
                    const uint32* blk = mPackDir[k]; if (!blk) continue;
                    const uint32* val = blk + 2 * (mNS + 1);
                    for (uint32 i = blk[buf * (mNS + 1) + shard], e = blk[buf * (mNS + 1) + shard + 1]; i < e; i++)
                        start[((val[i] - lo) >> CS) + 1]++;
                    continue;
                }
                const uint32* hv = mPackDir[k] + (buf == 0 ? 0 : mPackCount[k]);
                for (int p = 0; p < mPackCount[k]; p++) {
                    uint32 v = hv[p];
                    if ((((uint64)v * nshards) >> 32) != (uint64)shard) continue;
                    start[((v - lo) >> CS) + 1]++;
                }
            }
            for (uint64 c = 0; c < nch; c++) start[c + 1] += start[c];
            ent.resize(start[nch]);
            std::vector<uint64> pos(start.begin(), start.end() - 1);
            for (long k = 0; k < np; k++) {
                const uint64 base = (uint64)mPackOffset[k];
                if (mNS > 0) {
                    const uint32* blk = mPackDir[k]; if (!blk) continue;
                    const uint32* val = blk + 2 * (mNS + 1); const uint16* idx = (const uint16*)(val + 2 * (size_t)mPackCount[k]);
                    for (uint32 i = blk[buf * (mNS + 1) + shard], e = blk[buf * (mNS + 1) + shard + 1]; i < e; i++) {
                        const uint64 rel = val[i] - lo;
                        ent[pos[rel >> CS]++] = ((base + idx[i]) << 32) | (rel & cmask);
                    }
                    continue;
                }
                const uint32* hv = mPackDir[k] + (buf == 0 ? 0 : mPackCount[k]);
                for (int p = 0; p < mPackCount[k]; p++) {
                    uint32 v = hv[p];
                    if ((((uint64)v * nshards) >> 32) != (uint64)shard) continue;
                    uint64 rel = v - lo;
                    ent[pos[rel >> CS]++] = ((base + p) << 32) | (rel & cmask);
                }
            }
            for (uint64 c = 0; c < nch; c++) {
                const uint64 a = start[c], b = start[c + 1];
                for (uint64 i = a; i < b; i++) {
                    const uint64 e = ent[i]; const uint32 r = (uint32)(e & cmask); const uint8 m = (uint8)(1u << (r & 7));
                    flag[e >> 32] = (bmc[r >> 3] & m) != 0; bmc[r >> 3] |= m;
                }
                for (uint64 i = a; i < b; i++) bmc[(uint32)(ent[i] & cmask) >> 3] = 0;
            }
        }
        std::vector<uint64>().swap(ent);
    } else
    for (int buf = 0; buf < 2; buf++) {
        uint8* bm = (uint8*)calloc(bits / 8 + 2, 1);
        uint8* flag = buf == 0 ? mFlag0 : mFlag1;
        const int AHEAD = 32;
        long ring[AHEAD]; uint32 rv[AHEAD]; int rn = 0, rh = 0;   // small queue of owned (index, value) to prefetch
        for (long k = 0; k < np; k++) {
            long base = mPackOffset[k];
            const uint32* blk = mPackDir[k];
            const bool part = mNS > 0;
            const uint32* hv = part ? (blk ? blk + 2 * (mNS + 1) : NULL) : mPackDir[k] + (buf == 0 ? 0 : mPackCount[k]);
            const uint16* idx = part && blk ? (const uint16*)(hv + 2 * (size_t)mPackCount[k]) : NULL;
            const int pa = part ? (blk ? (int)blk[buf * (mNS + 1) + shard] : 0) : 0;
            const int pb = part ? (blk ? (int)blk[buf * (mNS + 1) + shard + 1] : 0) : mPackCount[k];
            for (int q = pa; q < pb; q++) {
                const int p = part ? idx[q] : q;
                uint32 v = hv[q];
                if (!part && (((uint64)v * nshards) >> 32) != (uint64)shard) continue;
                uint64 rel = v - lo;
                __builtin_prefetch(bm + (rel >> 3), 1, 0);
                if (rn == AHEAD) {
                    // apply the oldest queued transition (queue preserves input order)
                    uint64 r0 = rv[rh] - lo; uint8 m = (uint8)(1u << (r0 & 7));
                    flag[ring[rh]] = (bm[r0 >> 3] & m) != 0; bm[r0 >> 3] |= m;
                    rh = (rh + 1) % AHEAD; rn--;
                }
                int tail = (rh + rn) % AHEAD; ring[tail] = base + p; rv[tail] = v; rn++;
            }
        }
        while (rn > 0) {
            uint64 r0 = rv[rh] - lo; uint8 m = (uint8)(1u << (r0 & 7));
            flag[ring[rh]] = (bm[r0 >> 3] & m) != 0; bm[r0 >> 3] |= m;
            rh = (rh + 1) % AHEAD; rn--;
        }
        free(bm);
        (void)bits;
    }
    barrier(nshards);
    // phase 3: count pairs whose two bits were both already set (split by index range)
    long a = mTotalPairs * shard / nshards, b = mTotalPairs * (shard + 1) / nshards;
    long d = 0;
    for (long i = a; i < b; i++) d += (mFlag0[i] & mFlag1[i]);
    mDetDups += d;
    barrier(nshards);
    if (shard == 0) {
        mTotalReads = (unsigned long)mTotalPairs;
        mDupReads = (unsigned long)mDetDups.load();
        if (getenv("FASTP_DEBUG_DUP"))
            fprintf(stderr, "DETDUP pairs=%ld dups=%ld\n", mTotalPairs, mDetDups.load());
    }
}

bool Duplicate::checkRead(Read* r) {
    // max mBufNum is 8 (accuracy level 6), stack-allocate to avoid heap alloc per read
    uint64 positions[8] = {0};
    int len = r->length();
    seq2intvector(r->mSeq->c_str(), len, positions);
    bool isDup = applyBloomFilter(positions);

    mTotalReads++;
    if(isDup)
        mDupReads++;

    return isDup;
}

bool Duplicate::checkPair(Read* r1, Read* r2) {
    // max mBufNum is 8 (accuracy level 6), stack-allocate to avoid heap alloc per read
    uint64 positions[8] = {0};
    seq2intvector(r1->mSeq->c_str(), r1->length(), positions);
    seq2intvector(r2->mSeq->c_str(), r2->length(), positions, r1->length());
    bool isDup = applyBloomFilter(positions);

    mTotalReads++;
    if(isDup)
        mDupReads++;

    return isDup;
}

bool Duplicate::applyBloomFilter(uint64* positions) {
    bool isDup = true;
    for(int i=0; i<mBufNum; i++) {
        uint64 pos = positions[i] % mBufLenInBits;
        uint64 bytePos = pos >> 3;
        uint32 bitOffset = pos & 0x07;
        uint8 byte = (0x01) << bitOffset;

        //isDup = isDup && (mDupBuf[i * mBufLenInBytes + bytePos] & byte);
        uint8 ret = atomic_fetch_or(mDupBuf + i * mBufLenInBytes + bytePos, byte);
        isDup &= (ret & byte) != 0;
    }
    return isDup;
}

double Duplicate::getDupRate() {
    if(mTotalReads == 0)
        return 0.0;
    return (double)mDupReads/(double)mTotalReads;
}