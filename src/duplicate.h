#ifndef DUPLICATE_H
#define DUPLICATE_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include "read.h"
#include "options.h"
#include "common.h"
#include <atomic>
#include <vector>
#include <mutex>
#include <condition_variable>

using namespace std;

class Duplicate{
public:
    Duplicate(Options* opt, bool deterministicPE = false);
    ~Duplicate();

    bool checkRead(Read* r1);
    bool checkPair(Read* r1, Read* r2);
    void seq2intvector(const char* data, int len, uint64* output, int posOffset = 0);

    double getDupRate();

    // Exact fast path (accuracy level 1 geometry: 2 buffers x 2^32 bits). The Bloom index
    // is positions[i] mod 2^32 and the hash is linear, so it is computed mod 2^32 as
    // sum_p P_i[p]*v(c_p) + C_i[len]. Same bytes, same fetch_or operations, same order.
    bool fastSupported() const { return mFast; }
    void hashPairFast(Read* r1, Read* r2, uint32* h0, uint32* h1);
    void hashPairFastRaw(const char* s1, int l1, const char* s2, int l2, uint32* h0, uint32* h1);
    void hashReadFast(Read* r, uint32* h0, uint32* h1);
    void hashReadFastRaw(const char* s, int l, uint32* h0, uint32* h1);
    inline void prefetchFast(uint32 h0, uint32 h1) {
        __builtin_prefetch((const void*)(mDupBuf + (h0 >> 3)), 1, 0);
        __builtin_prefetch((const void*)(mDupBuf + mBufLenInBytes + (h1 >> 3)), 1, 0);
    }
    inline bool applyFast(uint32 h0, uint32 h1) {
        uint8 m0 = (uint8)(1u << (h0 & 7)), m1 = (uint8)(1u << (h1 & 7));
        uint8 r0 = atomic_fetch_or(mDupBuf + (h0 >> 3), m0);
        uint8 r1 = atomic_fetch_or(mDupBuf + mBufLenInBytes + (h1 >> 3), m1);
        return ((r0 & m0) != 0) & ((r1 & m1) != 0);
    }
    void addCounts(uint64 total, uint64 dups) { mTotalReads += total; mDupReads += dups; }

    // Deterministic serial-order mode (candidate). Workers store per-pack (h0, h1); at the end,
    // W workers each replay the Bloom transitions of one hash-value shard in input order.
    // A pair is a duplicate iff its h0 bit and its h1 bit were already set, which equals
    // the single-thread (input-order) result exactly.
    bool deterministic() const { return mDeterministic; }
    void enableDeterministic() { /* decided at construction */ }
    void storePack(long packIndex, uint32* h, int count);   // h = [h0 x count | h1 x count], takes ownership
    void endPhase(int shard, int nshards);                  // called by every worker with a barrier
    void barrier(int n);
    // integer results (tests and diagnostics)
    uint64 totalCount() const { return mTotalReads.load(); }
    uint64 dupCount() const { return mDupReads.load(); }

private:
    // D3 (F16): bounded-memory deterministic mode. Once more than mStreamAfter reads/pairs have been stored, every
    // stored pack is applied, in input (pack) order and as soon as all earlier packs have been applied, to two 2^32-bit
    // tables (the same 2 x 512 MiB the shared Bloom filter allocates), and then freed. Each value's bit is tested and
    // set in input order, exactly as the single-thread filter does, so the result equals the -w1 oracle; memory is
    // bounded by the tables plus the packs not yet applicable, instead of growing by about 28 bytes per read.
    long mStreamAfter;                    // < 0: never (FASTP_DISABLE_D3)
    std::atomic<bool> mStream;
    std::atomic<long> mStored;            // reads/pairs stored before the switch
    uint8* mBits;                         // [2^29 bytes: buffer 0 | 2^29 bytes: buffer 1], allocated on the switch
    // F17: the tables are allocated (not zeroed) on the switch and zeroed cooperatively in 8 MiB chunks by whichever
    // workers store or drain next; no pack is applied before every chunk is zero (mTablesReady, release/acquire).
    std::atomic<bool> mTablesReady;
    std::atomic<long> mZeroNext;          // next chunk to claim
    std::atomic<long> mZeroDone;          // chunks finished
    std::atomic<long> mBpBase;            // first pack index after the switch (backpressure base)
    bool helpZero();                      // zero unclaimed chunks; returns mTablesReady
    std::mutex mApplyMtx;                 // guards mNextApply, mStreamTotal, mStreamDups and the tables
    long mNextApply;
    uint64 mStreamTotal, mStreamDups;
    // Per-pack slots in lazily created chunks (value-initialized, so every atomic is constructed; only touched chunks
    // use memory). count and fmt are written before blk is release-published; the applier reads only slots.
    struct D3Slot { std::atomic<uint32*> blk; int count; uint8 fmt; };   // fmt 1 = D2 block, 2 = plain [h0|h1]
    static const int D3_CH_BITS = 14;                 // 16384 packs per chunk
    static const long D3_MAX_CHUNKS = 1L << 17;      // 2^31 packs in all
    static const long D3_ZERO_CHUNKS = 128;          // F17: 1 GiB of tables zeroed in 8 MiB chunks
    std::atomic<D3Slot*>* mChunks;
    std::mutex mChunkMtx;
    D3Slot* slot(long k);                             // creates the chunk if needed
    D3Slot* slotIfAny(long k);                        // NULL if the chunk does not exist
    // Backlog bound: a worker whose pack is more than mMaxAhead packs past the oldest unapplied pack waits (it holds no
    // lock) until the gap closes. Off with --split, where a stopped worker may leave packs that are never stored.
    bool mBackpressure;
    long mMaxAhead;
    std::atomic<long> mNextApplyA;                    // mirror of mNextApply, written under mApplyMtx
    std::mutex mWaitMtx;
    std::condition_variable mWaitCV;
    // Diagnostics, printed with FASTP_DEBUG_DUP
    std::atomic<long> mStatMaxAhead, mStatWaits, mStatWaitNs, mStatApplyNs, mStatDrains, mStatApplied;
    long mStatTailPacks, mStatTailNs;
    // Test hook: FASTP_D3_TEST_DELAY=K:MS sleeps MS ms at the start of storePack(K) (after the caller's writer calls)
    long mTestDelayPack;
    int mTestDelayMs;
    // Test hook: FASTP_D3_TEST_PREPUB=K:MS sleeps MS ms in storePack(K) after its format is chosen, just before it is
    // published (the window in which streaming can start under a pack that chose the D2 format)
    long mTestPrepubPack;
    int mTestPrepubMs;
    void enterStream();
    void streamDrain();
    uint64 applyPackLocked(const uint32* blk, int count, int fmt);   // returns duplicates in the pack; frees nothing

    void initPrimeArrays();
    bool applyBloomFilter(uint64* positions);

private:
    Options* mOptions;
    uint64 mBufLenInBits;
    uint64 mBufLenInBytes;
    uint32 mBufNum;
    atomic_uchar* mDupBuf;
    uint64* mPrimeArrays;
    atomic_ulong mTotalReads;
    atomic_ulong mDupReads;
    uint64 mOffsetMask;
    bool mFast;
    bool mDeterministic;
    int mNS;          // D2: end-phase shard count (== thread count); 0 = hashes stored unpartitioned
    uint32** mPackDir;
    int* mPackCount;
    long mPackCap;
    std::atomic<long> mMaxPack;
    long* mPackOffset;
    uint8* mFlag0;
    uint8* mFlag1;
    long mTotalPairs;
    std::atomic<long> mDetDups;
    std::mutex mBarMtx;
    std::condition_variable mBarCV;
    int mBarCount;
    long mBarGen;
    std::vector<uint32> mP0, mP1, mC0, mC1;
    uint8 mLut[256];
    void dotFast(const char* s, int len, int off, uint32& a0, uint32& a1);
    
};

#endif