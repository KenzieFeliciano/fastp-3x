#include "writerthread.h"
#include "fqgz.h"

thread_local long g_fastp_pack_seq = -1;
thread_local bool g_fastp_erole = false;
#include <map>
namespace {
struct F9Job { WriterThread* w; size_t seq; string* data; };
// key: (sequence, writer address) -> oldest pack first; both mates of a pack sit next to each other
std::map<std::pair<size_t, uintptr_t>, F9Job> gJobs;
}
std::atomic<long> g_f9Queued{0}, g_f9Drained{0}, g_f9Self{0};
std::mutex WriterThread::sJobMtx;
int WriterThread::sJobCap = 0;
bool WriterThread::tryQueueJob(WriterThread* w, size_t seq, string* data) {
    std::lock_guard<std::mutex> lk(sJobMtx);
    if ((int)gJobs.size() >= sJobCap) return false;
    gJobs.emplace(std::make_pair(seq, (uintptr_t)w), F9Job{w, seq, data});
    return true;
}
bool WriterThread::drainOneJob(int tid) {
    F9Job j;
    {
        std::lock_guard<std::mutex> lk(sJobMtx);
        if (gJobs.empty()) return false;
        j = gJobs.begin()->second;
        gJobs.erase(gJobs.begin());
    }
    j.w->compressDeposit(tid, j.seq, j.data);
    g_f9Drained.fetch_add(1, std::memory_order_relaxed);
    return true;
}
std::mutex WriterThread::sAQMtx;
std::condition_variable WriterThread::sAQCV;
#include "util.h"
#include <memory.h>
#include <unistd.h>
#include <fcntl.h>
#include <cerrno>
#include <cstring>
#include <thread>
#include <chrono>

// F16 memory accounting (FASTP_DEBUG_MEM): live allocated capacity of pwrite output buffers, each buffer counted once
// from allocation to free whatever its owner (worker, reorder ring, async queue, in-flight write, recycle pool), plus
// high-water marks of the per-owner counts sampled by the main thread.
static std::atomic<long> gWbLive(0), gWbLiveHW(0), gWbN(0), gWbNHW(0);
static std::atomic<long> gHwPool(0), gHwQueue(0), gHwQueueBytes(0), gHwRing(0), gHwInflight(0);
static inline void hwMax(std::atomic<long>& hw, long v) { long c = hw.load(std::memory_order_relaxed); while (v > c && !hw.compare_exchange_weak(c, v)) {} }
static inline char* wbNew(size_t cap) {
    char* b = new char[cap];
    hwMax(gWbLiveHW, gWbLive.fetch_add((long)cap) + (long)cap);
    hwMax(gWbNHW, gWbN.fetch_add(1) + 1);
    return b;
}
static inline void wbDel(char* b, size_t cap) {
    if (!b) return;
    delete[] b;
    gWbLive.fetch_sub((long)cap); gWbN.fetch_sub(1);
}
void WriterThread::memReport() {
    if (!getenv("FASTP_DEBUG_MEM")) return;
    fprintf(stderr, "WBUF live-capacity HW %.1f MiB in %ld buffers (now %.1f MiB, %ld); sampled HW: pool %ld, queue %ld (%.1f MiB payload), "
            "ring %ld, in-flight %ld\n", gWbLiveHW.load() / 1048576.0, gWbNHW.load(), gWbLive.load() / 1048576.0, gWbN.load(),
            gHwPool.load(), gHwQueue.load(), gHwQueueBytes.load() / 1048576.0, gHwRing.load(), gHwInflight.load());
}

WriterThread::WriterThread(Options* opt, string filename, bool isSTDOUT){
    mOptions = opt;
    mWriter1 = NULL;
    mInputCompleted = false;
    mFilename = filename;

    mPwriteMode = !isSTDOUT && ends_with(filename, ".gz") && mOptions->thread > 1;
    mFd = -1;
    mOffsetRing = NULL;
    mNextSeq = NULL;
    mCompressors = NULL;
    mFq = NULL;
    mFqMode = 0; mSampleFq = 0; mSampleL4 = 0; mSampleN = 0;
    mCostsReady = false; mCosts = NULL; mDecCount = 0; mDecL4 = 0; mDecided = 0; mCpNext = 1; mCpSf = 0; mCpSl = 0; mTrig = -1;
    for (int m = 0; m < 4; m++) mDecSumL[m] = 0;
    for (int m = 0; m < 4; m++) { mSampleLvl[m] = 0; mDecLvl[m] = 0; }
    mDecL4 = 0;
    mCompBufs3 = NULL; mCompBufSizes3 = NULL; mBest3IsSet = NULL;
    mCompBufs2 = NULL; mCompBufSizes2 = NULL;
    mPending = NULL;
    mNextCommit = 0;
    mCommitOffset = 0;
    mDeposited = 0;
    mWritesInFlight = 0;
    mAQBytes = 0;
    mRingReady = 0;
    mAsyncWrites = false;   // F14: opt-in per serviced writer (enableAsync); F12 enabled it for every writer
    mCompBufs = NULL;
    mCompBufSizes = NULL;
    mBufferLists = NULL;

    if (mPwriteMode) {
        mFd = open(mFilename.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (mFd < 0)
            error_exit("Failed to open for pwrite: " + mFilename);
        // IO2: optional uncached output (same bytes, same offsets); avoids dirty page-cache build-up and close() flush stalls
        if (!getenv("FASTP_CACHE_OUT")) fcntl(mFd, F_NOCACHE, 1);   // F7 default: uncached output; FASTP_CACHE_OUT=1 restores cached writes
        mOffsetRing = new OffsetSlot[OFFSET_RING_SIZE];
        mPending = new PendingPack[OFFSET_RING_SIZE];
        for (int i = 0; i < OFFSET_RING_SIZE; i++) { mPending[i].buf = NULL; mPending[i].size = 0; mPending[i].cap = 0; mPending[i].seq = 0; mPending[i].ready = false; }
        mNextSeq = new size_t[mOptions->thread];
        for (int t = 0; t < mOptions->thread; t++)
            mNextSeq[t] = t;
        mCompressors = new libdeflate_compressor*[mOptions->thread];
        for (int t = 0; t < mOptions->thread; t++)
            mCompressors[t] = libdeflate_alloc_compressor(mOptions->compression);
#ifdef FASTP_EXPERIMENTAL_FQGZ
        // The submission build must reproduce the original gzip bytes.
        if (mOptions->compression == 4 && !getenv("FASTP_DISABLE_FQGZ")) {
            mFq = new FqGz*[mOptions->thread];
            for (int t = 0; t < mOptions->thread; t++)
                mFq[t] = fqgz_new(mOptions->compression);
            mFqL[0] = NULL; mFqL[3] = mFq;
            mCosts = new FqCosts[4];
            mCostsLoaded.assign(4 * mOptions->thread, 0);
            for (int m = 1; m <= 2; m++) {
                mFqL[m] = new FqGz*[mOptions->thread];
                for (int t = 0; t < mOptions->thread; t++) { mFqL[m][t] = fqgz_new(mOptions->compression); fqgz_set_mode(mFqL[m][t], m); }
            }
            mCompBufs2 = new char*[mOptions->thread];
            mCompBufSizes2 = new size_t[mOptions->thread];
            for (int t = 0; t < mOptions->thread; t++) { mCompBufs2[t] = NULL; mCompBufSizes2[t] = 0; }
            mCompBufs3 = new char*[mOptions->thread];
            mCompBufSizes3 = new size_t[mOptions->thread];
            mBest3IsSet = new int[mOptions->thread];
            for (int t = 0; t < mOptions->thread; t++) { mCompBufs3[t] = NULL; mCompBufSizes3[t] = 0; mBest3IsSet[t] = 0; }
        }
#endif
        size_t initBufSize = PACK_SIZE * 500;
        mCompBufs = new char*[mOptions->thread];
        mCompBufSizes = new size_t[mOptions->thread];
        for (int t = 0; t < mOptions->thread; t++) {
            mCompBufs[t] = wbNew(initBufSize);
            mCompBufSizes[t] = initBufSize;
        }
        mWorkingBufferList = 0;
        mBufferLength = 0;
    } else {
        initWriter(filename, isSTDOUT);
        initBufferLists();
        mWorkingBufferList = 0;
        mBufferLength = 0;
    }
}

WriterThread::~WriterThread() {
    cleanup();
}

bool WriterThread::isCompleted()
{
    if (mPwriteMode) return true;  // no writer thread needed
    return mInputCompleted && (mBufferLength==0);
}

bool WriterThread::setInputCompleted() {
    if (mPwriteMode) {
        setInputCompletedPwrite();
        mInputCompleted = true;
        return true;
    }
    mInputCompleted = true;
    for(int t=0; t<mOptions->thread; t++) {
        mBufferLists[t]->setProducerFinished();
    }
    return true;
}

void WriterThread::setInputCompletedPwrite() {
    // Called by the last worker after every worker has returned from its final input(), so
    // normally nothing is ready and nothing is in flight. Both are still handled defensively.
    WriteItem items[COMMIT_BATCH];
    for (;;) {
        size_t n;
        {
            std::lock_guard<std::mutex> lk(mCommitMutex);
            n = collectReadyLocked(items, COMMIT_BATCH);
            mWritesInFlight.fetch_add((long)n);
        }
        writeCollected(items, n);
        if (n < COMMIT_BATCH) break;
    }
    while (mWritesInFlight.load() != 0)
        std::this_thread::yield();
    std::lock_guard<std::mutex> lk(mCommitMutex);
    if (mNextCommit != mDeposited)
        error_exit("pwrite ordered commit incomplete");
    ftruncate(mFd, mCommitOffset);
}

void WriterThread::output(){
    if (mPwriteMode) return;  // no-op
    SingleProducerSingleConsumerList<string*>* list = mBufferLists[mWorkingBufferList];
    if(!list->canBeConsumed()) {
        usleep(100);
    } else {
        string* str = list->consume();
        mWriter1->write(str->data(), str->length());
        delete str;
        mBufferLength--;
        mWorkingBufferList = (mWorkingBufferList+1)%mOptions->thread;
    }
}

void WriterThread::input(int tid, string* data) {
    if (mPwriteMode) {
        inputPwrite(tid, data);
        return;
    }
    mBufferLists[tid]->produce(data);
    mBufferLength++;
}

char* WriterThread::takeBuffer(size_t* cap) {
    {
        std::lock_guard<std::mutex> lk(mPoolMutex);
        if (!mBufPool.empty()) {
            char* b = mBufPool.back().first; *cap = mBufPool.back().second;
            mBufPool.pop_back();
            return b;
        }
    }
    *cap = PACK_SIZE * 500;
    return wbNew(*cap);
}

void WriterThread::recycleBuffers(WriteItem* items, size_t n) {
    // bounded pool: surplus buffers are freed (outside the lock)
    const size_t poolMax = 4 * (size_t)mOptions->thread;
    size_t kept = 0;
    {
        std::lock_guard<std::mutex> lk(mPoolMutex);
        while (kept < n && mBufPool.size() < poolMax) {
            mBufPool.push_back(std::make_pair(items[kept].buf, items[kept].cap));
            kept++;
        }
    }
    for (size_t i = kept; i < n; i++)
        wbDel(items[i].buf, items[i].cap);
}

size_t WriterThread::collectReadyLocked(WriteItem* items, size_t max) {
    // caller holds mCommitMutex. Reserves file offsets for contiguous ready packs in sequence
    // order and hands them (with buffer ownership) to the caller, which writes them unlocked.
    size_t n = 0;
    while (n < max) {
        PendingPack& p = mPending[mNextCommit & (OFFSET_RING_SIZE - 1)];
        if (!p.ready || p.seq != mNextCommit)
            break;
        items[n].buf = p.buf; items[n].cap = p.cap; items[n].size = p.size; items[n].off = mCommitOffset;
        n++;
        mCommitOffset += p.size;
        p.buf = NULL; p.ready = false;
        mRingReady.fetch_sub(1, std::memory_order_relaxed);
        mNextCommit++;
    }
    return n;
}

void WriterThread::writeAt(const char* buf, size_t size, size_t off) {
    // F16 test hook: FASTP_TEST_SLOW_WRITE=US sleeps US microseconds before each write, only for output files whose
    // name contains FASTP_TEST_SLOW_FILE when that is set (slow or asymmetric output streams). Bytes are unchanged.
    static const long slowUs = getenv("FASTP_TEST_SLOW_WRITE") ? atol(getenv("FASTP_TEST_SLOW_WRITE")) : 0;
    if (slowUs > 0) {
        const char* only = getenv("FASTP_TEST_SLOW_FILE");
        if (!only || mFilename.find(only) != string::npos)
            std::this_thread::sleep_for(std::chrono::microseconds(slowUs));
    }
    size_t written = 0;
    while (written < size) {
        ssize_t ret = pwrite(mFd, buf + written, size - written, off + written);
        if (ret < 0) {
            if (errno == EINTR) continue;
            error_exit("pwrite failed: " + string(strerror(errno)));
        }
        if (ret == 0)
            error_exit("pwrite returned 0 (disk full?)");
        written += ret;
    }
}

void WriterThread::submitItems(WriteItem* items, size_t n) {
    if (n == 0) return;
    // F11: deeper bound (default 1024 packs per output file, FASTP_AQ_MAX overrides; F10 used 64) so a brief device
    // write pause is absorbed by the main thread's queue instead of blocking every worker in pwrite. Offsets are
    // reserved at deposit, so the bytes and their positions are unchanged.
    static const size_t kMaxQ = getenv("FASTP_AQ_MAX") ? (size_t)atol(getenv("FASTP_AQ_MAX")) : 1024;
    // F16: also bounded by queued bytes (default 4 MiB per output file, FASTP_AQ_MAX_MB overrides). With only the
    // pack-count bound, a lagging main thread let each file's queue hold hundreds of compressed packs, which put
    // F16's paired-end peak RSS about 90 MiB above stock (runs/memknobs.tsv). Same fallback as before when full.
    static const size_t kMaxBytes = (getenv("FASTP_AQ_MAX_MB") ? (size_t)atol(getenv("FASTP_AQ_MAX_MB")) : 4) << 20;
    size_t done = 0;
    {
        std::lock_guard<std::mutex> lk(sAQMtx);
        while (done < n && mAQ.size() < kMaxQ && mAQBytes + items[done].size <= kMaxBytes) {
            mAQBytes += items[done].size;
            mAQ.push_back(items[done++]);
        }
    }
    if (done) sAQCV.notify_one();
    if (done < n) writeCollected(items + done, n - done);   // queue full: write it here, as before
}

void WriterThread::enableAsync() {
    mAsyncWrites = mPwriteMode && getenv("FASTP_DISABLE_AW1") == NULL;
}

bool WriterThread::asyncPending() {
    std::lock_guard<std::mutex> lk(sAQMtx);
    return !mAQ.empty();
}

bool WriterThread::serviceAsync() {
    if (!mPwriteMode) return false;
    static const bool memDbg = getenv("FASTP_DEBUG_MEM") != NULL;
    if (memDbg) {
        { std::lock_guard<std::mutex> lk(mPoolMutex); hwMax(gHwPool, (long)mBufPool.size()); }
        { std::lock_guard<std::mutex> lk(sAQMtx); hwMax(gHwQueue, (long)mAQ.size()); hwMax(gHwQueueBytes, (long)mAQBytes); }
        hwMax(gHwRing, mRingReady.load(std::memory_order_relaxed));
        hwMax(gHwInflight, mWritesInFlight.load());
    }
    bool any = false;
    for (;;) {
        WriteItem it;
        {
            std::lock_guard<std::mutex> lk(sAQMtx);
            if (mAQ.empty()) break;
            it = mAQ.front(); mAQ.pop_front();
            mAQBytes -= it.size;
        }
        writeCollected(&it, 1);   // pwrite at the reserved offset, recycle the buffer, mWritesInFlight--
        any = true;
    }
    return any;
}

void WriterThread::writeCollected(WriteItem* items, size_t n) {
    if (n == 0) return;
    for (size_t i = 0; i < n; i++)
        writeAt(items[i].buf, items[i].size, items[i].off);
    recycleBuffers(items, n);
    mWritesInFlight.fetch_sub((long)n);
}

bool WriterThread::fallbackFor(long m) {
    // Deterministic running check: checkpoints c (multiples of 128) are folded in index order; once the
    // cumulative chosen-level bytes exceed 0.99 x cumulative L4 bytes at checkpoint c, every member
    // m >= c + 512 uses libdeflate L4. Checkpoints <= m - 512 are always compressed before m can be
    // read (reader backpressure + bounded commit window), and waits only target earlier members.
    const long CP_EVERY = 128, CP_DELAY = 512;
    std::unique_lock<std::mutex> lk(mFqMtx);
    long cmax = m - CP_DELAY;
    int level = mDecided.load();
    while (mTrig < 0 && mCpNext * CP_EVERY <= cmax) {
        while (mCp.find(mCpNext) == mCp.end()) mFqCV.wait(lk);
        std::pair<long, long> v = mCp[mCpNext];
        mCpSf += v.first; mCpSl += v.second;
        if ((mDecSumL[level] + mCpSf) * 100 > (mDecL4 + mCpSl) * 99) {
            mTrig = mCpNext * CP_EVERY;
            if (getenv("FASTP_DEBUG_FQ")) fprintf(stderr, "FQMODE %s fallback from member %ld\n", mFilename.c_str(), mTrig + CP_DELAY);
        }
        mCpNext++;
    }
    return mTrig >= 0 && mTrig <= cmax;
}

void WriterThread::inputPwrite(int tid, string* data) {
    // sequence first (needed for the sampling decision)
    size_t seq;
    if (g_fastp_pack_seq >= 0) {
        seq = (size_t)g_fastp_pack_seq;
    } else {
        seq = mNextSeq[tid];
        mNextSeq[tid] += mOptions->thread;
    }
    // F9: an E-role worker hands the member to the compressing workers while the queue has room
    if (g_fastp_erole && g_fastp_pack_seq >= 0) {
        if (tryQueueJob(this, seq, data)) { g_f9Queued.fetch_add(1, std::memory_order_relaxed); return; }
        g_f9Self.fetch_add(1, std::memory_order_relaxed);
    }
    compressDeposit(tid, seq, data);
}

void WriterThread::compressDeposit(int tid, size_t seq, string* data) {
    size_t bound = mFq ? fqgz_bound(data->size()) : libdeflate_gzip_compress_bound(mCompressors[tid], data->size());
    if (bound > mCompBufSizes[tid]) {
        wbDel(mCompBufs[tid], mCompBufSizes[tid]);
        mCompBufs[tid] = wbNew(bound);
        mCompBufSizes[tid] = bound;
    }
    size_t outsize = 0;
    static const int kForce = getenv("FASTP_FQ_FORCE") ? atoi(getenv("FASTP_FQ_FORCE")) : 0;
    const long SAMPLE_N = 96, CP_EVERY = 128;
    if (!mFq) {
        outsize = libdeflate_gzip_compress(mCompressors[tid], data->data(), data->size(), mCompBufs[tid], bound);
    } else {
        // 1) frozen per-file cost models, derived deterministically from member 0
        if (!mCostsReady.load(std::memory_order_acquire)) {
            if (seq == 0) {
                for (int L = 1; L <= 3; L++) {
                    fqgz_set_mode(mFqL[L][tid], L);
                    fqgz_warm(mFqL[L][tid], data->data(), data->size());
                    fqgz_get_costs(mFqL[L][tid], &mCosts[L]);
                }
                std::lock_guard<std::mutex> lk(mFqMtx);
                mCostsReady.store(true, std::memory_order_release);
                mFqCV.notify_all();
            } else {
                std::unique_lock<std::mutex> lk(mFqMtx);
                while (!mCostsReady.load(std::memory_order_acquire)) mFqCV.wait(lk);
            }
        }
        for (int L = 1; L <= 3; L++) {
            char& ld = mCostsLoaded[L * mOptions->thread + tid];
            if (!ld) { fqgz_set_mode(mFqL[L][tid], L); fqgz_set_frozen_costs(mFqL[L][tid], &mCosts[L]); ld = 1; }
        }
        size_t b2 = libdeflate_gzip_compress_bound(mCompressors[tid], data->size());
        if (b2 > mCompBufSizes2[tid]) { delete[] mCompBufs2[tid]; mCompBufs2[tid] = new char[b2]; mCompBufSizes2[tid] = b2; }
        if ((long)seq < SAMPLE_N && !kForce) {
            // 2) sample member: L4 and all effort levels; write the smallest (ties: lowest level, L4 last)
            size_t l4s = libdeflate_gzip_compress(mCompressors[tid], data->data(), data->size(), mCompBufs2[tid], b2);
            if (l4s == 0) error_exit("gzip compression failed");
            size_t sz[4] = {0, 0, 0, 0}; size_t best = l4s; int bestL = 4;
            for (int L = 1; L <= 3; L++) {
                sz[L] = fqgz_compress(mFqL[L][tid], data->data(), data->size(), mCompBufs[tid], bound);
                if (sz[L] == 0) error_exit("gzip compression failed");
                if (sz[L] < best || (sz[L] == best && bestL == 4)) { best = sz[L]; bestL = L; }
            }
            if (bestL == 4) { memcpy(mCompBufs[tid], mCompBufs2[tid], l4s); outsize = l4s; }
            else { if (bestL != 3) outsize = fqgz_compress(mFqL[bestL][tid], data->data(), data->size(), mCompBufs[tid], bound); else outsize = sz[3]; }
            std::lock_guard<std::mutex> lk(mFqMtx);
            for (int L = 1; L <= 3; L++) mDecSumL[L] += (long)sz[L];
            mDecL4 += (long)l4s;
            if (++mDecCount == SAMPLE_N) {
                int want = 4;
                for (int L = 1; L <= 3; L++) if (mDecSumL[L] * 100 <= mDecL4 * 98) { want = L; break; }
                mDecided.store(want, std::memory_order_release);
                if (getenv("FASTP_DEBUG_FQ"))
                    fprintf(stderr, "FQMODE %s L4=%ld fast=%ld med=%ld full=%ld -> %d\n", mFilename.c_str(), mDecL4.load(), mDecSumL[1], mDecSumL[2], mDecSumL[3], want);
                mFqCV.notify_all();
            }
        } else {
            int level = kForce;
            if (!level) {
                std::unique_lock<std::mutex> lk(mFqMtx);
                while (mDecided.load(std::memory_order_acquire) == 0) mFqCV.wait(lk);
                level = mDecided.load();
            }
            if (level <= 3 && !kForce && fallbackFor((long)seq)) level = 4;
            if (level <= 3 && !kForce && (long)seq % CP_EVERY == 0) {
                // 3) checkpoint: chosen level and L4, write the smaller, record for the running check
                size_t l4s = libdeflate_gzip_compress(mCompressors[tid], data->data(), data->size(), mCompBufs2[tid], b2);
                size_t fqs = fqgz_compress(mFqL[level][tid], data->data(), data->size(), mCompBufs[tid], bound);
                if (l4s == 0 || fqs == 0) error_exit("gzip compression failed");
                if (l4s < fqs) { memcpy(mCompBufs[tid], mCompBufs2[tid], l4s); outsize = l4s; } else outsize = fqs;
                std::lock_guard<std::mutex> lk(mFqMtx);
                mCp[(long)seq / CP_EVERY] = std::make_pair((long)fqs, (long)l4s);
                mFqCV.notify_all();
            } else if (level <= 3) {
                outsize = fqgz_compress(mFqL[level][tid], data->data(), data->size(), mCompBufs[tid], bound);
            } else {
                outsize = libdeflate_gzip_compress(mCompressors[tid], data->data(), data->size(), mCompBufs[tid], bound);
            }
        }
    }
    if (outsize == 0)
        error_exit("libdeflate gzip compression failed");
    delete data;

    WriteItem items[COMMIT_BATCH];
    size_t n = 0;
    bool own = false, gave = false;
    size_t ownOff = 0;
    {
        std::unique_lock<std::mutex> lk(mCommitMutex);
        // bounded reorder window: never run more than half the ring ahead of the commit point
        while (seq >= mNextCommit + OFFSET_RING_SIZE / 2)
            mCommitCV.wait(lk);
        if (seq == mNextCommit) {
            // fast path: this pack is next in order; reserve its offset, write from the worker buffer
            own = true;
            ownOff = mCommitOffset;
            mCommitOffset += outsize;
            mNextCommit++;
        } else {
            PendingPack& p = mPending[seq & (OFFSET_RING_SIZE - 1)];
            if (p.ready)
                error_exit("pwrite reorder ring overflow");
            // hand the worker buffer itself to the ring (no copy); a replacement is taken below
            p.buf = mCompBufs[tid]; p.cap = mCompBufSizes[tid];
            p.size = outsize; p.seq = seq; p.ready = true;
            mRingReady.fetch_add(1, std::memory_order_relaxed);
            gave = true;
        }
        mDeposited++;
        n = collectReadyLocked(items, COMMIT_BATCH);
        mWritesInFlight.fetch_add((long)n + (own ? 1 : 0));
    }
    if (own || n)
        mCommitCV.notify_all();
    if (gave) {
        // the deposited buffer now belongs to the ring / whichever thread commits it
        mCompBufs[tid] = NULL; mCompBufSizes[tid] = 0;
    }
    if (own) {
        if (mAsyncWrites) {
            // AW1: hand the worker buffer over with its reserved offset; the worker takes a replacement
            WriteItem it; it.buf = mCompBufs[tid]; it.cap = mCompBufSizes[tid]; it.size = outsize; it.off = ownOff;
            mCompBufs[tid] = takeBuffer(&mCompBufSizes[tid]);
            submitItems(&it, 1);
        } else {
            // mCompBufs[tid] is private to this worker until its next inputPwrite call
            writeAt(mCompBufs[tid], outsize, ownOff);
            mWritesInFlight.fetch_sub(1);
        }
    }
    for (;;) {
        if (mAsyncWrites) submitItems(items, n); else writeCollected(items, n);
        if (n < COMMIT_BATCH) break;
        {
            std::lock_guard<std::mutex> lk(mCommitMutex);
            n = collectReadyLocked(items, COMMIT_BATCH);
            mWritesInFlight.fetch_add((long)n);
        }
        if (n)
            mCommitCV.notify_all();
    }
    if (gave)
        mCompBufs[tid] = takeBuffer(&mCompBufSizes[tid]);
}

void WriterThread::closeFast() {
    if (mPwriteMode) { if (mFd >= 0) { close(mFd); mFd = -1; } return; }
    cleanup();
}

void WriterThread::cleanup() {
    if (mPwriteMode) {
        if (mFd >= 0) { close(mFd); mFd = -1; }
        delete[] mOffsetRing; mOffsetRing = NULL;
        if (mPending) { for (int i = 0; i < OFFSET_RING_SIZE; i++) wbDel(mPending[i].buf, mPending[i].cap); delete[] mPending; mPending = NULL; }
        for (size_t i = 0; i < mBufPool.size(); i++) wbDel(mBufPool[i].first, mBufPool[i].second);
        mBufPool.clear();
        delete[] mNextSeq; mNextSeq = NULL;
        if (mCompressors) {
            for (int t = 0; t < mOptions->thread; t++)
                libdeflate_free_compressor(mCompressors[t]);
            delete[] mCompressors; mCompressors = NULL;
        }
        delete[] mCosts; mCosts = NULL;
        if (mFq) {
            for (int m = 1; m <= 2; m++) { for (int t = 0; t < mOptions->thread; t++) fqgz_free(mFqL[m][t]); delete[] mFqL[m]; }
            for (int t = 0; t < mOptions->thread; t++)
                fqgz_free(mFq[t]);
            delete[] mFq; mFq = NULL;
        }
        if (mCompBufs2) {
            for (int t = 0; t < mOptions->thread; t++) delete[] mCompBufs2[t];
            delete[] mCompBufs2; mCompBufs2 = NULL; delete[] mCompBufSizes2; mCompBufSizes2 = NULL;
            for (int t = 0; t < mOptions->thread; t++) delete[] mCompBufs3[t];
            delete[] mCompBufs3; mCompBufs3 = NULL; delete[] mCompBufSizes3; mCompBufSizes3 = NULL; delete[] mBest3IsSet; mBest3IsSet = NULL;
        }
        if (mCompBufs) {
            for (int t = 0; t < mOptions->thread; t++)
                wbDel(mCompBufs[t], mCompBufSizes[t]);
            delete[] mCompBufs; mCompBufs = NULL;
        }
        delete[] mCompBufSizes; mCompBufSizes = NULL;
        return;
    }
    deleteWriter();
    if (mBufferLists) {
        for(int t=0; t<mOptions->thread; t++)
            delete mBufferLists[t];
        delete[] mBufferLists;
        mBufferLists = NULL;
    }
}

void WriterThread::deleteWriter() {
    if(mWriter1 != NULL) {
        delete mWriter1;
        mWriter1 = NULL;
    }
}

void WriterThread::initWriter(string filename1, bool isSTDOUT) {
    deleteWriter();
    mWriter1 = new Writer(mOptions, filename1, mOptions->compression, isSTDOUT);
}

void WriterThread::initBufferLists() {
    mBufferLists = new SingleProducerSingleConsumerList<string*>*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++) {
        mBufferLists[t] = new SingleProducerSingleConsumerList<string*>();
    }
}
