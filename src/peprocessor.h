#ifndef PE_PROCESSOR_H
#define PE_PROCESSOR_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include "read.h"
#include <cstdlib>
#include <condition_variable>
#include <mutex>
#include <thread>
#include "options.h"
#include "threadconfig.h"
#include "filter.h"
#include "umiprocessor.h"
#include "overlapanalysis.h"
#include "writerthread.h"
#include "duplicate.h"
#include "readpool.h"


using namespace std;

typedef struct ReadPairRepository ReadPairRepository;

class PairEndProcessor{
public:
    PairEndProcessor(Options* opt);
    ~PairEndProcessor();
    bool process();

private:
    bool processPairEnd(ReadPack* leftPack, ReadPack* rightPack, ThreadConfig* config);
    void readerTask(bool isLeft);
    void interleavedReaderTask();
    void processorTask(ThreadConfig* config);
    void processorLoopDynamic(ThreadConfig* config);
    void processorLoopDynamicInner(ThreadConfig* config, bool prole);
    void initConfig(ThreadConfig* config);
    void initOutput();
    void closeOutput();
    void statInsertSize(Read* r1, Read* r2, OverlapResult& ov, int frontTrimmed1 = 0, int frontTrimmed2 = 0);
    int getPeakInsertSize();
    void writerTask(WriterThread* config);
    void recycleToPool1(int tid, Read* r);
    void recycleToPool2(int tid, Read* r);
    // P1 (worker-side parsing): the reader thread copies fast-path records' raw text into the pack; the
    // worker that processes the pack builds the Read objects from its own recycled objects
    void materializePack(ReadPack* pack, int tid);
    // F1: default-option packs whose records are all raw text are processed from that text, without
    // building Read objects (see processRawLoop)
    void processRawLoop(ReadPack* leftPack, ReadPack* rightPack, ThreadConfig* config, int tid, bool isizeRole,
                        string& outstr1, string& outstr2, uint32* detHash, int packPairs, int& readPassed);
    bool mRawFast;
    std::atomic<long> mF1RawPacks{0}, mF1GeneralPacks{0};   // diagnostic only (FASTP_F1_STATS)
    void takeRaw(char*& raw, size_t& cap);
    void giveRaw(char* raw, size_t cap);

private:
    atomic_bool mLeftReaderFinished;
    atomic_bool mRightReaderFinished;
    alignas(128) atomic_int mFinishedThreads;
    Options* mOptions;
    Filter* mFilter;
    UmiProcessor* mUmiProcessor;
    atomic_long* mInsertSizeHist;
    WriterThread* mLeftWriter;
    WriterThread* mRightWriter;
    WriterThread* mUnpairedLeftWriter;
    WriterThread* mUnpairedRightWriter;
    WriterThread* mMergedWriter;
    WriterThread* mFailedWriter;
    WriterThread* mOverlappedWriter;
    Duplicate* mDuplicate;
    SingleProducerSingleConsumerList<ReadPack*>** mLeftInputLists;
    SingleProducerSingleConsumerList<ReadPack*>** mRightInputLists;
    size_t mLeftPackReadCounter;
    size_t mRightPackReadCounter;
    alignas(128) atomic_long mPackProcessedCounter;
    ReadPool* mLeftReadPool;
    ReadPool* mRightReadPool;
    bool mP1;
    std::mutex mRawMtx;
    std::vector<std::pair<char*, size_t>> mRawFree;
    std::vector<std::vector<Read*>> mLocalReads;   // indexed by worker thread id
    atomic_bool shouldStopReading;
    std::mutex mBackpressureMtx;
    std::condition_variable mBackpressureCV;
    // candidate: dynamic pack scheduling (exact; default configuration only)
    static const int DYN_RING = 256;
    bool mDynamic;
    std::atomic<ReadPack*>* mLeftRing;
    std::atomic<ReadPack*>* mRightRing;
    std::atomic<long>* mLeftTag;
    std::atomic<long>* mRightTag;
    alignas(128) std::atomic<long> mNextClaim;
    std::atomic<long> mLeftTotal;
    std::atomic<long> mRightTotal;
    // candidate: exact delta post-filter statistics
    bool mDeltaStats;
    // candidate: adapter-map replay in baseline per-thread order (pack k -> virtual thread k % W)
    struct AdapterSeq { std::mutex m; long next; std::map<long, std::vector<AdapterEvent> > pending; };
    AdapterSeq* mAdSeq;
    ThreadConfig** mConfigs;
    std::vector<Stats*> mCorr1;
    std::vector<Stats*> mCorr2;
};


#endif