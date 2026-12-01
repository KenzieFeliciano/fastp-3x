#ifndef SE_PROCESSOR_H
#define SE_PROCESSOR_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include "read.h"
#include <cstdlib>
#include <condition_variable>
#include <mutex>
#include <atomic>
#include <thread>
#include "options.h"
#include "threadconfig.h"
#include "filter.h"
#include "umiprocessor.h"
#include "writerthread.h"
#include "duplicate.h"
#include "singleproducersingleconsumerlist.h"
#include "readpool.h"

using namespace std;

typedef struct ReadRepository ReadRepository;

class SingleEndProcessor{
public:
    SingleEndProcessor(Options* opt);
    ~SingleEndProcessor();
    bool process();

private:
    // F14: packIndex is the pack's input order (pack k goes to worker k % W, consumed in order)
    bool processSingleEnd(ReadPack* pack, ThreadConfig* config, long packIndex);
    void readerTask();
    void processorTask(ThreadConfig* config);
    void initConfig(ThreadConfig* config);
    void initOutput();
    void closeOutput();
    void writerTask(WriterThread* config);
    void recycleToPool(int tid, Read* r);
    // F22: single-end raw-text packs (as paired-end P1/F1)
    void takeRaw(char*& raw, size_t& cap);
    void giveRaw(char* raw, size_t cap);
    void materializePack(ReadPack* pack);
    void processRawLoop(ReadPack* pack, ThreadConfig* config, int tid, string& outstr, uint32* detHash, int& readPassed);

private:
    Options* mOptions;
    atomic_bool mReaderFinished;
    alignas(128) atomic_int mFinishedThreads;
    Filter* mFilter;
    UmiProcessor* mUmiProcessor;
    WriterThread* mLeftWriter;
    WriterThread* mFailedWriter;
    Duplicate* mDuplicate;
    bool mDetDup;   // F14: deterministic (input-order) duplication, as in the paired-end candidate
    // F20: delta statistics, as in the paired-end candidate: post-filter statistics = pre-filter statistics
    // minus, per thread, the removed tail of a shortened read or the whole of a read without a post-filter record
    bool mDeltaStats;
    vector<Stats*> mCorr1;
    // F22: mRawFast: the option set for which processRawLoop() performs every step of the per-read loop; the
    // reader then keeps records as raw text (scanFast), as the paired-end P1 reader does
    bool mRawFast;
    std::atomic<long> mF22RawPacks{0}, mF22GeneralPacks{0};   // FASTP_F22_STATS
    std::mutex mRawMtx;
    std::vector<std::pair<char*, size_t>> mRawFree;
    SingleProducerSingleConsumerList<ReadPack*>** mInputLists;
    size_t mPackReadCounter;
    alignas(128) atomic_long mPackProcessedCounter;
    ReadPool* mReadPool;
    std::mutex mBackpressureMtx;
    std::condition_variable mBackpressureCV;
};


#endif