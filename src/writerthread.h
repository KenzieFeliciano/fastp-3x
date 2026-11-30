#ifndef WRITER_THREAD_H
#define WRITER_THREAD_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include <map>
#include "writer.h"
#include "options.h"
#include <atomic>
#include <mutex>
#include <deque>
#include <condition_variable>
#include <libdeflate.h>
#include "singleproducersingleconsumerlist.h"

using namespace std;

static constexpr int OFFSET_RING_SIZE = 512;
// candidate: pack index of the pack being processed by this thread in dynamic-scheduling mode (-1 = static)
extern thread_local long g_fastp_pack_seq;
// F9 role placement: true on a worker that only processes and queues its gzip members for the compressing workers
extern thread_local bool g_fastp_erole;

struct alignas(64) OffsetSlot {
    std::atomic<size_t> cumulative_offset{0};
    std::atomic<size_t> published_seq{SIZE_MAX};
};

class WriterThread{
public:
    WriterThread(Options* opt, string filename, bool isSTDOUT = false);
    ~WriterThread();

    void initWriter(string filename1, bool isSTDOUT = false);
    void initBufferLists();

    void cleanup();
    void closeFast();   // Z1: pwrite mode closes the descriptor only (memory is left to the process exit)

    bool isCompleted();
    void output();
    void input(int tid, string* data);
    bool setInputCompleted();

    long bufferLength() {return mBufferLength;};

    // F9: compress one member and deposit it at sequence `seq` (the body of inputPwrite after sequencing)
    void compressDeposit(int tid, size_t seq, string* data);
    // F9: process-wide queue of member jobs from E-role workers, taken oldest sequence first by compressing workers.
    // Each job is one libdeflate call on the same input; the executing thread's compressor and buffers are used.
    static void setJobCap(int cap) { sJobCap = cap; }
    static bool drainOneJob(int tid);
    string getFilename() {return mFilename;}
    bool isPwriteMode() {return mPwriteMode;}

private:
    void deleteWriter();
    void inputPwrite(int tid, string* data);
    void setInputCompletedPwrite();

private:
    Writer* mWriter1;
    Options* mOptions;
    string mFilename;

    bool mInputCompleted;
    atomic_long mBufferLength;
    SingleProducerSingleConsumerList<string*>** mBufferLists;
    int mWorkingBufferList;

    // pwrite mode: parallel libdeflate gz compression + direct file write
    bool mPwriteMode;
    int mFd;
    OffsetSlot* mOffsetRing;
    size_t* mNextSeq;
    struct FqGz** mFq;  // candidate: FASTQ-aware encoder per worker (level 4 only); effort 3
    struct FqGz** mFqL[4];  // per-effort encoders (index 1..3)
    // deterministic per-file encoder control: frozen costs from member 0, level decided on members 0..95,
    // running check every 128th member that takes effect 512 members later
    std::mutex mFqMtx;
    std::condition_variable mFqCV;
    std::atomic<bool> mCostsReady;
    struct FqCosts* mCosts;            // [4], index 1..3
    std::vector<char> mCostsLoaded;    // [4 * threads]
    long mDecCount, mDecSumL[4];
    std::atomic<int> mDecided;         // 0 pending, 1..3 level, 4 libdeflate L4
    std::map<long, std::pair<long, long> > mCp;   // checkpoint index -> (fq bytes, L4 bytes)
    long mCpNext, mCpSf, mCpSl, mTrig;
    bool fallbackFor(long seq);
    // candidate: per-file encoder choice. Sampled members are compressed both ways and the smaller
    // is written; FQ is kept only while sampled FQ bytes <= 0.98 (initial) / 0.99 (running) x L4 bytes.
    std::atomic<int> mFqMode;          // 0 = sampling, 1..3 = FQ effort, 4 = libdeflate L4
    std::atomic<long> mSampleFq, mSampleL4, mSampleN;
    char** mCompBufs2;
    char** mCompBufs3;
    size_t* mCompBufSizes3;
    int* mBest3IsSet;
    std::atomic<long> mSampleLvl[4];
    std::atomic<long> mDecLvl[4];
    std::atomic<long> mDecL4;
    size_t* mCompBufSizes2;
    // candidate: non-blocking ordered commit. Workers deposit compressed packs by sequence;
    // whoever holds mCommitMutex writes every contiguous ready pack at the running offset.
    struct PendingPack { char* buf; size_t size; size_t cap; size_t seq; bool ready; };
    PendingPack* mPending;
    size_t mNextCommit;
    size_t mCommitOffset;
    size_t mDeposited;
    std::mutex mCommitMutex;
    std::condition_variable mCommitCV;
    std::vector<std::pair<char*, size_t> > mBufPool;
    // W1: no pwrite and no memcpy under mCommitMutex. Under the lock a pack only gets its file
    // offset reserved (in sequence order); the reserving thread writes it after unlocking.
    // Out-of-order packs hand their whole worker buffer to the ring slot (swap, no copy).
    enum { COMMIT_BATCH = 32 };
    struct WriteItem { char* buf; size_t cap; size_t size; size_t off; };
    std::mutex mPoolMutex;                 // guards mBufPool only; never held together with a pwrite
    std::atomic<long> mWritesInFlight;     // packs with a reserved offset whose pwrite has not finished
    char* takeBuffer(size_t* cap);
    void recycleBuffers(WriteItem* items, size_t n);
    size_t collectReadyLocked(WriteItem* items, size_t max);
    void writeAt(const char* buf, size_t size, size_t off);
    void writeCollected(WriteItem* items, size_t n);
public:
    // AW1: async output writes. Workers hand (buffer, size, reserved offset) to a bounded queue that the
    // otherwise idle main thread drains with pwrite; a worker writes an item itself when the queue is full.
    // Same bytes at the same offsets; no thread is added.
    // F14: AW1 is off unless the owning processor calls enableAsync() before any input(); it must then run a
    // main-thread loop calling serviceAsync() until every worker has finished, or setInputCompleted() never returns.
    void enableAsync();
    bool serviceAsync();                    // main thread: write everything queued now; true if anything was written
    bool asyncPending();
    static std::mutex sJobMtx;
    static int sJobCap;
    static bool tryQueueJob(WriterThread* w, size_t seq, string* data);
    static std::mutex sAQMtx;
    static std::condition_variable sAQCV;
private:
    std::deque<WriteItem> mAQ;              // guarded by sAQMtx
    size_t mAQBytes;                        // F16: bytes held by mAQ (guarded by sAQMtx)
    std::atomic<long> mRingReady;           // F16: reorder-ring slots holding a buffer (diagnostics)
public:
    static void memReport();                // F16: FASTP_DEBUG_MEM summary to stderr
private:
    bool mAsyncWrites;
    void submitItems(WriteItem* items, size_t n);
    libdeflate_compressor** mCompressors;
    char** mCompBufs;       // per-worker pre-allocated compress output buffers
    size_t* mCompBufSizes;  // per-worker buffer sizes
};

#endif
