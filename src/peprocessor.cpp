#include "peprocessor.h"
#include "packpublication.h"
#include "fastqreader.h"
#include <iostream>
#include <unistd.h>
#include <functional>
#include <thread>
#include <chrono>
#include <memory.h>
#include "util.h"
#include "adaptertrimmer.h"
#include "basecorrector.h"
#include "jsonreporter.h"
#include "htmlreporter.h"
#include "polyx.h"
#include <pthread/qos.h>
#include <sys/resource.h>
// QP1 (diagnostic): optional per-role thread QoS, e.g. FASTP_QOS_R=ut to steer the inflating readers toward E-cores.

// QP2 (diagnostic): per-phase worker QoS, FASTP_QOS_PHASE=<lo>,<hi> or <lo>/<hi> (e.g. ut/ui): <lo> while a worker processes a
// pack, <hi> while it compresses, so the scheduler can place per-read work on E-cores and compression on P-cores.
static qos_class_t fastpQosOf(const char* v) {
    if (!strncmp(v, "bg", 2)) return QOS_CLASS_BACKGROUND; if (!strncmp(v, "ut", 2)) return QOS_CLASS_UTILITY;
    if (!strncmp(v, "in", 2)) return QOS_CLASS_USER_INITIATED; if (!strncmp(v, "ui", 2)) return QOS_CLASS_USER_INTERACTIVE;
    return QOS_CLASS_DEFAULT;
}
static void fastpPhaseQos(int hi) {
    static const char* v = getenv("FASTP_QOS_PHASE");
    if (!v) return;
    static const char* sep = strpbrk(v, ",/");
    static const qos_class_t lo = fastpQosOf(v), hq = fastpQosOf(sep ? sep + 1 : v);
    pthread_set_qos_class_self_np(hi ? hq : lo, 0);
}
extern std::atomic<long> g_f9Queued, g_f9Drained, g_f9Self;
static std::atomic<long> g_f9Packs[2];
static void fastpRoleQos(const char* env) {
    const char* v = getenv(env); if (!v) return;
    qos_class_t q = QOS_CLASS_DEFAULT;
    if (!strcmp(v, "bg")) q = QOS_CLASS_BACKGROUND; else if (!strcmp(v, "ut")) q = QOS_CLASS_UTILITY;
    else if (!strcmp(v, "in")) q = QOS_CLASS_USER_INITIATED; else if (!strcmp(v, "ui")) q = QOS_CLASS_USER_INTERACTIVE;
    pthread_set_qos_class_self_np(q, 0);
        setiopolicy_np(IOPOL_TYPE_DISK, IOPOL_SCOPE_THREAD, IOPOL_IMPORTANT);   // placement only: keep normal disk priority
}

PairEndProcessor::PairEndProcessor(Options* opt){
    mOptions = opt;
    mLeftReaderFinished = false;
    mRightReaderFinished = false;
    mFinishedThreads = 0;
    mFilter = new Filter(opt);
    mUmiProcessor = new UmiProcessor(opt);

    int isizeBufLen = mOptions->insertSizeMax + 1;
    mInsertSizeHist = new atomic_long[isizeBufLen];
    memset(mInsertSizeHist, 0, sizeof(atomic_long)*isizeBufLen);
    mLeftWriter =  NULL;
    mRightWriter = NULL;
    mUnpairedLeftWriter =  NULL;
    mUnpairedRightWriter = NULL;
    mMergedWriter = NULL;
    mFailedWriter = NULL;
    mOverlappedWriter = NULL;
    shouldStopReading = false;

    mDuplicate = NULL;
    mDynamic = false;
    mLeftRing = NULL;
    mRightRing = NULL;
    mNextClaim = 0;
    mLeftTotal = -1;
    mRightTotal = -1;
    mDeltaStats = false;
    mRawFast = false;
    mAdSeq = NULL;
    mConfigs = NULL;
    if(mOptions->duplicate.enabled) {
        mDuplicate = new Duplicate(mOptions, !mOptions->duplicate.dedup && !getenv("FASTP_DISABLE_DETDUP"));
    }

    mLeftPackReadCounter = 0;
    mRightPackReadCounter = 0;
    mPackProcessedCounter = 0;

    mLeftReadPool = new ReadPool(mOptions);
    mRightReadPool = new ReadPool(mOptions);
    // P1 is off under --phred64: there, read() converts qualities only for newly constructed reads, and
    // that path is kept exactly as it was
    mP1 = !mOptions->phred64 && getenv("FASTP_DISABLE_P1") == NULL;
    mLocalReads.resize(mOptions->thread);
}

PairEndProcessor::~PairEndProcessor() {
    delete mInsertSizeHist;
    if(mDuplicate) {
        delete mDuplicate;
        mDuplicate = NULL;
    }
    if(mLeftReadPool) {
        delete mLeftReadPool;
        mLeftReadPool = NULL;
    }
    if(mRightReadPool) {
        delete mRightReadPool;
        mRightReadPool = NULL;
    }
    delete[] mLeftInputLists;
    delete[] mRightInputLists;
}

void PairEndProcessor::initOutput() {
    if(!mOptions->unpaired1.empty())
        mUnpairedLeftWriter = new WriterThread(mOptions, mOptions->unpaired1);

    if(!mOptions->unpaired2.empty() && mOptions->unpaired2 != mOptions->unpaired1)
        mUnpairedRightWriter = new WriterThread(mOptions, mOptions->unpaired2);

    if(mOptions->merge.enabled) {
        if(!mOptions->merge.out.empty())
            mMergedWriter = new WriterThread(mOptions, mOptions->merge.out);
    }

    if(!mOptions->failedOut.empty())
        mFailedWriter = new WriterThread(mOptions, mOptions->failedOut);

    if(!mOptions->overlappedOut.empty())
        mOverlappedWriter = new WriterThread(mOptions, mOptions->overlappedOut);

    if(mOptions->out1.empty() && !mOptions->outputToSTDOUT)
        return;
    
    mLeftWriter = new WriterThread(mOptions, mOptions->out1, mOptions->outputToSTDOUT);
    if(!mOptions->out2.empty())
        mRightWriter = new WriterThread(mOptions, mOptions->out2);
}

void PairEndProcessor::closeOutput() {
    if(mLeftWriter) {
        delete mLeftWriter;
        mLeftWriter = NULL;
    }
    if(mRightWriter) {
        delete mRightWriter;
        mRightWriter = NULL;
    }
    if(mMergedWriter) {
        delete mMergedWriter;
        mMergedWriter = NULL;
    }
    if(mFailedWriter) {
        delete mFailedWriter;
        mFailedWriter = NULL;
    }
    if(mOverlappedWriter) {
        delete mOverlappedWriter;
        mOverlappedWriter = NULL;
    }
    if(mUnpairedLeftWriter) {
        delete mUnpairedLeftWriter;
        mUnpairedLeftWriter = NULL;
    }
    if(mUnpairedRightWriter) {
        delete mUnpairedRightWriter;
        mUnpairedRightWriter = NULL;
    }
}

void PairEndProcessor::initConfig(ThreadConfig* config) {
    if(mOptions->out1.empty())
        return;
    if(mOptions->split.enabled) {
        config->initWriterForSplit();
    }
}


bool PairEndProcessor::process(){
    if(!mOptions->split.enabled)
        initOutput();

    std::thread* readerLeft = NULL;
    std::thread* readerRight = NULL;
    std::thread* readerInterveleaved = NULL;

    mLeftInputLists = new SingleProducerSingleConsumerList<ReadPack*>*[mOptions->thread];
    mRightInputLists = new SingleProducerSingleConsumerList<ReadPack*>*[mOptions->thread];

    ThreadConfig** configs = new ThreadConfig*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        mLeftInputLists[t] = new SingleProducerSingleConsumerList<ReadPack*>();
        mRightInputLists[t] = new SingleProducerSingleConsumerList<ReadPack*>();
        configs[t] = new ThreadConfig(mOptions, t, true);
        configs[t]->setInputListPair(mLeftInputLists[t], mRightInputLists[t]);
        initConfig(configs[t]);
    }

    mDynamic = !mOptions->interleavedInput && mOptions->thread > 1
        && mLeftWriter && mRightWriter && mLeftWriter->isPwriteMode() && mRightWriter->isPwriteMode()
        && !mUnpairedLeftWriter && !mUnpairedRightWriter && !mMergedWriter && !mFailedWriter && !mOverlappedWriter
        && !mOptions->split.enabled && !mOptions->overRepAnalysis.enabled && mOptions->readsToProcess == 0
        && !mOptions->duplicate.dedup && !mOptions->merge.enabled && !getenv("FASTP_DISABLE_DYNAMIC");
    if (mDuplicate && !mOptions->duplicate.dedup && !getenv("FASTP_DISABLE_DETDUP"))
        mDuplicate->enableDeterministic();
    mDeltaStats = !mOptions->merge.enabled && !mOptions->overRepAnalysis.enabled && !getenv("FASTP_DISABLE_DELTA_STATS");
    if (mDeltaStats) {
        for (int t = 0; t < mOptions->thread; t++) {
            mCorr1.push_back(new Stats(mOptions, false));
            mCorr2.push_back(new Stats(mOptions, true));
        }
    }
    // F1: exactly the option set for which processRawLoop() performs every step of the per-pair loop in
    // processPairEnd(); any other configuration keeps the unchanged loop. (Deterministic duplication and
    // raw-text packs are checked per pack.)
    mRawFast = mDeltaStats && mP1 && mDuplicate && !mOptions->duplicate.dedup
        && !mOptions->indexFilter.enabled && !mOptions->fixMGI && !mOptions->umi.enabled
        && mOptions->trim.front1 == 0 && mOptions->trim.tail1 == 0 && mOptions->trim.front2 == 0 && mOptions->trim.tail2 == 0
        && !mOptions->qualityCut.enabledFront && !mOptions->qualityCut.enabledTail && !mOptions->qualityCut.enabledRight
        // F2: polyG tail trimming is done in the raw loop (it only shortens the tail); polyX is not
        && !mOptions->polyXTrim.enabled
        && !mOptions->correction.enabled && !mOptions->adapter.allowGapOverlapTrimming
        && !mOptions->adapter.hasSeqR1 && !mOptions->adapter.hasSeqR2
        // adapter.hasFasta is left uninitialized by the baseline when no adapter FASTA is given; the general
        // loop then calls trimByMultiSequences() with an empty list, which does nothing. An empty list is
        // therefore the exact condition (and the flag itself is never read here).
        && mOptions->adapter.seqsInFasta.empty()
        && mOptions->trim.maxLen1 <= 0 && mOptions->trim.maxLen2 <= 0
        && !mOptions->merge.enabled && !mOptions->overRepAnalysis.enabled && !mOptions->complexityFilter.enabled
        && !mOptions->outputToSTDOUT && !mOptions->split.enabled && !mOptions->split.byFileLines
        && !mOptions->phred64 && !_DEBUG
        && mLeftWriter && mRightWriter
        && !mUnpairedLeftWriter && !mUnpairedRightWriter && !mMergedWriter && !mFailedWriter && !mOverlappedWriter
        && !getenv("FASTP_DISABLE_F1");
    if (getenv("FASTP_F1_STATS"))
        fprintf(stderr, "F1 options: rawFast=%d delta=%d p1=%d dup=%d polyG=%d seqR1=%d seqR2=%d fastaSeqs=%d maxLen=%d/%d writers=%d/%d\n",
                (int)mRawFast, (int)mDeltaStats, (int)mP1, mDuplicate != NULL, (int)mOptions->polyGTrim.enabled,
                (int)mOptions->adapter.hasSeqR1, (int)mOptions->adapter.hasSeqR2, (int)mOptions->adapter.seqsInFasta.size(),
                mOptions->trim.maxLen1, mOptions->trim.maxLen2, mLeftWriter != NULL, mRightWriter != NULL);
    mConfigs = configs;
    if (mDynamic) {
        mAdSeq = new AdapterSeq[mOptions->thread];
        for (int t = 0; t < mOptions->thread; t++) mAdSeq[t].next = t;
    }
    if (mDynamic) {
        mLeftRing = new std::atomic<ReadPack*>[DYN_RING];
        mRightRing = new std::atomic<ReadPack*>[DYN_RING];
        mLeftTag = new std::atomic<long>[DYN_RING];
        mRightTag = new std::atomic<long>[DYN_RING];
        for (int i = 0; i < DYN_RING; i++) { mLeftRing[i].store(NULL); mRightRing[i].store(NULL); mLeftTag[i].store(-1); mRightTag[i].store(-1); }
    }

    // F14: AW1 for every gzip pwrite writer of this run, enabled before any worker starts. The main-thread loop
    // below drains all of them. F12 enabled AW1 in every writer but drained only left/right, so --merge, --failed_out,
    // --unpaired*, --overlapped_out (and single-end) never completed.
    std::vector<WriterThread*> awWriters;
    if (getenv("FASTP_DISABLE_AW1") == NULL) {
        WriterThread* all[] = {mLeftWriter, mRightWriter, mUnpairedLeftWriter, mUnpairedRightWriter,
                               mMergedWriter, mFailedWriter, mOverlappedWriter};
        for (WriterThread* w : all)
            if (w && w->isPwriteMode()) { w->enableAsync(); awWriters.push_back(w); }
    }

    if(mOptions->interleavedInput)
        readerInterveleaved= new std::thread(std::bind(&PairEndProcessor::interleavedReaderTask, this));
    else {
        readerLeft = new std::thread(std::bind(&PairEndProcessor::readerTask, this, true));
        readerRight = new std::thread(std::bind(&PairEndProcessor::readerTask, this, false));
    }

    std::thread** threads = new thread*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        threads[t] = new std::thread(std::bind(&PairEndProcessor::processorTask, this, configs[t]));
    }

    std::thread* leftWriterThread = NULL;
    std::thread* rightWriterThread = NULL;
    std::thread* unpairedLeftWriterThread = NULL;
    std::thread* unpairedRightWriterThread = NULL;
    std::thread* mergedWriterThread = NULL;
    std::thread* failedWriterThread = NULL;
    std::thread* overlappedWriterThread = NULL;
    if(mLeftWriter && !mDynamic)   // candidate: pwrite-mode writer threads exit immediately; not needed
        leftWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mLeftWriter));
    if(mRightWriter && !mDynamic)   // candidate: pwrite-mode writer threads exit immediately; not needed
        rightWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mRightWriter));
    if(mUnpairedLeftWriter)
        unpairedLeftWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mUnpairedLeftWriter));
    if(mUnpairedRightWriter)
        unpairedRightWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mUnpairedRightWriter));
    if(mMergedWriter)
        mergedWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mMergedWriter));
    if(mFailedWriter)
        failedWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mFailedWriter));
    if(mOverlappedWriter)
        overlappedWriterThread = new std::thread(std::bind(&PairEndProcessor::writerTask, this, mOverlappedWriter));

    // AW1: while the workers run, the main thread performs their queued output writes. It keeps going
    // until every worker has finished and nothing is queued; the last worker's setInputCompleted()
    // waits for in-flight writes, which this loop completes. (F14: every enabled writer, not only left/right.)
    if (!awWriters.empty()) {
        for (;;) {
            bool did = false;
            for (WriterThread* w : awWriters) did = w->serviceAsync() || did;
            if (did) continue;
            if (mFinishedThreads.load(std::memory_order_acquire) >= mOptions->thread) {
                bool pending = false;
                for (WriterThread* w : awWriters) pending = w->asyncPending() || pending;
                if (!pending) break;
                continue;
            }
            std::unique_lock<std::mutex> lk(WriterThread::sAQMtx);
            WriterThread::sAQCV.wait_for(lk, std::chrono::milliseconds(1));
        }
    }
    if(readerInterveleaved) {
        readerInterveleaved->join();
    } else {
        readerLeft->join();
        readerRight->join();
    }
    for(int t=0; t<mOptions->thread; t++){
        threads[t]->join();
    }

    if(!mOptions->split.enabled) {
        if(leftWriterThread)
            leftWriterThread->join();
        if(rightWriterThread)
            rightWriterThread->join();
        if(unpairedLeftWriterThread)
            unpairedLeftWriterThread->join();
        if(unpairedRightWriterThread)
            unpairedRightWriterThread->join();
        if(mergedWriterThread)
            mergedWriterThread->join();
        if(failedWriterThread)
            failedWriterThread->join();
        if(overlappedWriterThread)
            overlappedWriterThread->join();
    }

    if(mOptions->verbose)
        loginfo("start to generate reports\n");

    // merge stats and filter results
    vector<Stats*> preStats1;
    vector<Stats*> postStats1;
    vector<Stats*> preStats2;
    vector<Stats*> postStats2;
    vector<FilterResult*> filterResults;
    for(int t=0; t<mOptions->thread; t++){
        preStats1.push_back(configs[t]->getPreStats1());
        postStats1.push_back(configs[t]->getPostStats1());
        preStats2.push_back(configs[t]->getPreStats2());
        postStats2.push_back(configs[t]->getPostStats2());
        filterResults.push_back(configs[t]->getFilterResult());
    }
    Stats* finalPreStats1 = Stats::merge(preStats1);
    Stats* finalPostStats1 = mDeltaStats ? Stats::mergeFullBuffer(postStats1) : Stats::merge(postStats1);
    Stats* finalPreStats2 = Stats::merge(preStats2);
    Stats* finalPostStats2 = mDeltaStats ? Stats::mergeFullBuffer(postStats2) : Stats::merge(postStats2);
    if (mDeltaStats) {
        // post = pre + extra - corrections (all integer counters are sums over reads); corrections are
        // summed over full buffers because tail-only subtractions leave low cycles empty
        Stats* corr1 = Stats::mergeFullBuffer(mCorr1);
        Stats* corr2 = Stats::mergeFullBuffer(mCorr2);
        Stats* d1 = Stats::combineDelta(finalPreStats1, finalPostStats1, corr1);
        Stats* d2 = Stats::combineDelta(finalPreStats2, finalPostStats2, corr2);
        delete finalPostStats1; delete finalPostStats2; delete corr1; delete corr2;
        finalPostStats1 = d1; finalPostStats2 = d2;
        for (size_t t = 0; t < mCorr1.size(); t++) { delete mCorr1[t]; delete mCorr2[t]; }
        mCorr1.clear(); mCorr2.clear();
    }
    FilterResult* finalFilterResult = FilterResult::merge(filterResults);

    cerr << "Read1 before filtering:"<<endl;
    finalPreStats1->print();
    cerr << endl;
    cerr << "Read2 before filtering:"<<endl;
    finalPreStats2->print();
    cerr << endl;
    if(!mOptions->merge.enabled) {
        cerr << "Read1 after filtering:"<<endl;
        finalPostStats1->print();
        cerr << endl;
        cerr << "Read2 after filtering:"<<endl;
        finalPostStats2->print();
    } else {
        cerr << "Merged and filtered:"<<endl;
        finalPostStats1->print();
    }

    cerr << endl;
    cerr << "Filtering result:"<<endl;
    finalFilterResult->print();

    double dupRate = 0.0;
    if(mOptions->duplicate.enabled) {
        dupRate = mDuplicate->getDupRate();
        cerr << endl;
        cerr << "Duplication rate: " << dupRate * 100.0 << "%" << endl;
    }

    // insert size distribution
    int peakInsertSize = getPeakInsertSize();
    cerr << endl;
    cerr << "Insert size peak (evaluated by paired-end reads): " << peakInsertSize << endl;

    if(mOptions->merge.enabled) {
        cerr << endl;
        cerr << "Read pairs merged: " << finalFilterResult->mMergedPairs << endl;
        if(finalPostStats1->getReads() > 0) {
            double postMergedPercent = 100.0 * finalFilterResult->mMergedPairs / finalPostStats1->getReads();
            double preMergedPercent = 100.0 * finalFilterResult->mMergedPairs / finalPreStats1->getReads();
            cerr << "% of original read pairs: " << preMergedPercent << "%" << endl;
            cerr << "% in reads after filtering: " << postMergedPercent << "%" << endl;
        }
        cerr << endl;
    }

    // make JSON report
    JsonReporter jr(mOptions);
    jr.setDup(dupRate);
    jr.setInsertHist(mInsertSizeHist, peakInsertSize);
    jr.report(finalFilterResult, finalPreStats1, finalPostStats1, finalPreStats2, finalPostStats2);

    // make HTML report
    HtmlReporter hr(mOptions);
    hr.setDup(dupRate);
    hr.setInsertHist(mInsertSizeHist, peakInsertSize);
    hr.report(finalFilterResult, finalPreStats1, finalPostStats1, finalPreStats2, finalPostStats2);

    // Z1: once the reports are written, only the output files remain to be closed; the memory below is
    // left to the process exit instead of being freed piece by piece (FASTP_DISABLE_Z1 restores the frees)
    // F15: never with --split/--split_by_lines. The per-thread split writers live in the ThreadConfigs, which only
    // the cleanup below deletes (flushing and closing those files); F12 skipped it and main() then called _exit(0),
    // so each split file lost its last buffered data (186,000 of 200,000 pairs written in the F14 option matrix).
    static const bool z1 = getenv("FASTP_DISABLE_Z1") == NULL && !mOptions->split.enabled;
    if (z1) {
        {
            WriterThread* ws[7] = {mLeftWriter, mRightWriter, mMergedWriter, mFailedWriter, mOverlappedWriter, mUnpairedLeftWriter, mUnpairedRightWriter};
            for (WriterThread* w : ws) if (w) w->closeFast();
        }
        if (getenv("FASTP_F1_STATS"))
            fprintf(stderr, "F1 packs: raw=%ld general=%ld\n", mF1RawPacks.load(), mF1GeneralPacks.load());
        if (getenv("FASTP_ROLES_STATS"))
            fprintf(stderr, "F9 roles: packs P=%ld E=%ld; E members queued=%ld self-compressed=%ld; queued members compressed=%ld\n",
                    g_f9Packs[0].load(), g_f9Packs[1].load(), g_f9Queued.load(), g_f9Self.load(), g_f9Drained.load());
        return true;
    }
    // clean up
    for(int t=0; t<mOptions->thread; t++){
        delete threads[t];
        threads[t] = NULL;
        delete configs[t];
        configs[t] = NULL;
    }

    if(readerInterveleaved) {
        delete readerInterveleaved;
    } else {
        delete readerLeft;
        delete readerRight;
    }

    delete finalPreStats1;
    delete finalPostStats1;
    delete finalPreStats2;
    delete finalPostStats2;
    delete finalFilterResult;

    delete[] threads;
    delete[] configs;

    if(leftWriterThread)
        delete leftWriterThread;
    if(rightWriterThread)
        delete rightWriterThread;
    if(unpairedLeftWriterThread)
        delete unpairedLeftWriterThread;
    if(unpairedRightWriterThread)
        delete unpairedRightWriterThread;
    if(mergedWriterThread)
        delete mergedWriterThread;
    if(failedWriterThread)
        delete failedWriterThread;
    if(overlappedWriterThread)
        delete overlappedWriterThread;

    if(!mOptions->split.enabled)
        closeOutput();
    if (getenv("FASTP_F1_STATS"))
        fprintf(stderr, "F1 packs: raw=%ld general=%ld\n", mF1RawPacks.load(), mF1GeneralPacks.load());

    return true;
}

int PairEndProcessor::getPeakInsertSize() {
    int peak = 0;
    long maxCount = -1;
    for(int i=0; i<mOptions->insertSizeMax; i++) {
        if(mInsertSizeHist[i] > maxCount) {
            peak = i;
            maxCount = mInsertSizeHist[i];
        }
    }
    return peak;
}


// O2: if read r (pair p of pack) still equals its original raw record field for field, append that record's
// bytes, which are exactly what Read::appendToString writes (name '\n' seq '\n' strand '\n' quality '\n').
static inline bool fastp_append_raw_if_unchanged(Read* r, const ReadPack* pack, int p, string* out) {
    if (!pack->recs) return false;
    const uint32_t* rr = pack->recs + 4 * (size_t)p;
    if (rr[1] == UINT32_MAX) return false;
    const size_t l0 = rr[1], l1 = rr[2], l2 = rr[3];
    if (r->mName->size() != l0 || r->mSeq->size() != l1 || r->mStrand->size() != l2 || r->mQuality->size() != l1)
        return false;
    const char* b = pack->raw + rr[0];
    if (memcmp(r->mSeq->data(), b + l0 + 1, l1) != 0 || memcmp(r->mQuality->data(), b + l0 + 1 + l1 + 1 + l2 + 1, l1) != 0
        || memcmp(r->mName->data(), b, l0) != 0 || memcmp(r->mStrand->data(), b + l0 + 1 + l1 + 1, l2) != 0)
        return false;
    out->append(b, l0 + 1 + l1 + 1 + l2 + 1 + l1 + 1);
    return true;
}

void PairEndProcessor::recycleToPool1(int tid, Read* r) {
    if (mP1) {   // P1: the worker keeps its own recycled Read objects
        std::vector<Read*>& v = mLocalReads[tid];
        if (v.size() < 4096) v.push_back(r); else delete r;
        return;
    }
    // failed to recycle, then delete it
    if(!mLeftReadPool->input(tid, r))
        delete r;
}

void PairEndProcessor::recycleToPool2(int tid, Read* r) {
    if (mP1) {
        std::vector<Read*>& v = mLocalReads[tid];
        if (v.size() < 4096) v.push_back(r); else delete r;
        return;
    }
    // failed to recycle, then delete it
    if(!mRightReadPool->input(tid, r))
        delete r;
}

void PairEndProcessor::takeRaw(char*& raw, size_t& cap) {
    {
        std::lock_guard<std::mutex> lk(mRawMtx);
        if (!mRawFree.empty()) {
            raw = mRawFree.back().first;
            cap = mRawFree.back().second;
            mRawFree.pop_back();
            return;
        }
    }
    cap = (size_t)1 << 19;
    raw = (char*)malloc(cap);
    if (!raw) { cerr << "out of memory" << endl; exit(-1); }
}

void PairEndProcessor::giveRaw(char* raw, size_t cap) {
    if (!raw) return;
    std::lock_guard<std::mutex> lk(mRawMtx);
    mRawFree.push_back(std::make_pair(raw, cap));
}

// builds exactly the strings read()'s whole-record fast path assigns: name, sequence, strand, quality
void PairEndProcessor::materializePack(ReadPack* pack, int tid) {
    std::vector<Read*>& pool = mLocalReads[tid];
    for (int i = 0; i < pack->count; i++) {
        if (pack->data[i]) continue;
        const uint32_t* r = pack->recs + 4 * (size_t)i;
        const char* s = pack->raw + r[0];
        const size_t l0 = r[1], l1 = r[2], l2 = r[3];
        Read* rd;
        if (!pool.empty()) { rd = pool.back(); pool.pop_back(); }
        else rd = new Read(new string(), new string(), new string(), new string(), false);
        rd->mName->assign(s, l0);
        rd->mSeq->assign(s + l0 + 1, l1);
        rd->mStrand->assign(s + l0 + 1 + l1 + 1, l2);
        rd->mQuality->assign(s + l0 + 1 + l1 + 1 + l2 + 1, l1);
        pack->data[i] = rd;
    }
}

// F1: the per-pair loop of processPairEnd() for packs of raw-text records under the option set of
// mRawFast. With those options a read is only ever shortened at its tail (overlap adapter trimming), so
// the final read is a prefix of its raw sequence and quality and no Read object is needed. Every step
// below is the corresponding statement of the general loop, in the same order per Stats / FilterResult
// object; steps that the option set disables are omitted.
void PairEndProcessor::processRawLoop(ReadPack* leftPack, ReadPack* rightPack, ThreadConfig* config, int tid, bool isizeRole,
                                      string& outstr1, string& outstr2, uint32* detHash, int packPairs, int& readPassed) {
    Stats* const pre1 = config->getPreStats1();
    Stats* const pre2 = config->getPreStats2();
    Stats* const corr1 = mCorr1[tid];
    Stats* const corr2 = mCorr2[tid];
    FilterResult* const fr = config->getFilterResult();
    const bool adapterEnabled = mOptions->adapter.enabled;
    const bool polyG = mOptions->polyGTrim.enabled;
    const int polyGMinLen = mOptions->polyGTrim.minLen;
    const int dimerMaxLen = mOptions->adapter.dimerMaxLen;
    const int diffLimit = mOptions->overlapDiffLimit;
    const int overlapRequire = mOptions->overlapRequire;
    const double diffPercent = mOptions->overlapDiffPercentLimit/100.0;
    // pending runs of consecutive unchanged records (contiguous in the pack's raw text), appended at once
    const char* run1 = NULL; size_t run1Len = 0;
    const char* run2 = NULL; size_t run2Len = 0;
    const uint32_t* rr1 = leftPack->recs;
    const uint32_t* rr2 = rightPack->recs;
    for (int p = 0; p < packPairs; p++, rr1 += 4, rr2 += 4) {
        // the four fields of each mate: name b (n bytes), sequence s and quality q (L bytes), strand st (t bytes).
        // raw record: one contiguous text "name\nseq\nstrand\nqual\n"; otherwise the Read's strings.
        const char *b1, *s1, *st1, *q1, *b2, *s2, *st2, *q2;
        size_t n1, t1, n2, t2;
        int L1, L2;
        const bool raw1 = rr1[1] != UINT32_MAX, raw2 = rr2[1] != UINT32_MAX;
        if (raw1) {
            b1 = leftPack->raw + rr1[0]; n1 = rr1[1]; L1 = (int)rr1[2]; t1 = rr1[3];
            s1 = b1 + n1 + 1; st1 = s1 + L1 + 1; q1 = st1 + t1 + 1;
        } else {
            const Read* r = leftPack->data[p];
            b1 = r->mName->data(); n1 = r->mName->size(); s1 = r->mSeq->data(); L1 = (int)r->mSeq->size();
            st1 = r->mStrand->data(); t1 = r->mStrand->size(); q1 = r->mQuality->data();
        }
        if (raw2) {
            b2 = rightPack->raw + rr2[0]; n2 = rr2[1]; L2 = (int)rr2[2]; t2 = rr2[3];
            s2 = b2 + n2 + 1; st2 = s2 + L2 + 1; q2 = st2 + t2 + 1;
        } else {
            const Read* r = rightPack->data[p];
            b2 = r->mName->data(); n2 = r->mName->size(); s2 = r->mSeq->data(); L2 = (int)r->mSeq->size();
            st2 = r->mStrand->data(); t2 = r->mStrand->size(); q2 = r->mQuality->data();
        }

        // stats the original read before trimming
        pre1->statReadRaw(s1, q1, L1);
        pre2->statReadRaw(s2, q2, L2);

        mDuplicate->hashPairFastRaw(s1, L1, s2, L2, &detHash[p], &detHash[packPairs + p]);

        // F2: polyG tail trimming, before overlap analysis as in the general loop. G1/G2 are the read
        // lengths every later step of the general loop sees (r1->length(), r2->length()).
        int G1 = L1, G2 = L2;
        if (polyG) {
            G1 = PolyX::polyGTrimmedLen(s1, L1, polyGMinLen);
            G2 = PolyX::polyGTrimmedLen(s2, L2, polyGMinLen);
        }
        int len1 = G1, len2 = G2;
        bool isAdapterDimer = false;
        if (adapterEnabled || isizeRole) {
            OverlapResult ov = OverlapAnalysis::analyzeRaw(s1, G1, s2, G2, diffLimit, overlapRequire, diffPercent);
            // we only use thread 0 to evaluate ISIZE (before trimming in both places of the general loop)
            if (isizeRole) {
                int isize = mOptions->insertSizeMax;
                if(ov.overlapped) {
                    if(ov.offset > 0)
                        isize = G1 + G2 - ov.overlap_len;
                    else
                        isize = ov.overlap_len;
                }
                if(isize > mOptions->insertSizeMax)
                    isize = mOptions->insertSizeMax;
                mInsertSizeHist[isize]++;
            }
            if (adapterEnabled) {
                // AdapterTrimmer::trimByOverlapAnalysis with frontTrimmed1 == frontTrimmed2 == 0
                if (ov.overlapped && ov.offset < 0) {
                    const int ol = ov.overlap_len;
                    const int k1 = min(G1, ol);
                    const int k2 = min(G2, ol);
                    string adapter1(s1 + k1, (size_t)(G1 - k1));
                    string adapter2(s2 + k2, (size_t)(G2 - k2));
                    // Read::resize ignores a negative length
                    if (k1 >= 0) len1 = k1;
                    if (k2 >= 0) len2 = k2;
                    fr->addAdapterTrimmed(adapter1, adapter2);
                    fr->incTrimmedAdapterRead(1);
                    fr->incTrimmedAdapterRead(1);
                    if (len1 <= dimerMaxLen && len2 <= dimerMaxLen)
                        isAdapterDimer = true;
                }
            }
        }

        int result1 = mFilter->passFilterRaw(s1, q1, len1);
        int result2 = mFilter->passFilterRaw(s2, q2, len2);
        if (isAdapterDimer) {
            result1 = FAIL_ADAPTER_DIMER;
            result2 = FAIL_ADAPTER_DIMER;
        }
        config->addFilterResult(max(result1, result2), 2);

        if (result1 == PASS_FILTER && result2 == PASS_FILTER) {
            if (raw1 && len1 == L1) {
                const size_t sz = n1 + 1 + (size_t)L1 + 1 + t1 + 1 + (size_t)L1 + 1;
                if (run1 && run1 + run1Len == b1) run1Len += sz;
                else { if (run1Len) outstr1.append(run1, run1Len); run1 = b1; run1Len = sz; }
            } else {
                if (run1Len) { outstr1.append(run1, run1Len); run1Len = 0; }
                run1 = NULL;
                const size_t old = outstr1.size();
                outstr1.resize(old + n1 + (size_t)len1 + t1 + (size_t)len1 + 4);
                char* d = &outstr1[old];
                memcpy(d, b1, n1); d += n1; *d++ = '\n';
                memcpy(d, s1, len1); d += len1; *d++ = '\n';
                memcpy(d, st1, t1); d += t1; *d++ = '\n';
                memcpy(d, q1, len1); d += len1; *d++ = '\n';
                // delta statistics: the final read is a prefix of the original; a proper one loses its tail
                if (len1 < L1) corr1->statRaw(s1, q1, L1, len1, false);
            }
            if (raw2 && len2 == L2) {
                const size_t sz = n2 + 1 + (size_t)L2 + 1 + t2 + 1 + (size_t)L2 + 1;
                if (run2 && run2 + run2Len == b2) run2Len += sz;
                else { if (run2Len) outstr2.append(run2, run2Len); run2 = b2; run2Len = sz; }
            } else {
                if (run2Len) { outstr2.append(run2, run2Len); run2Len = 0; }
                run2 = NULL;
                const size_t old = outstr2.size();
                outstr2.resize(old + n2 + (size_t)len2 + t2 + (size_t)len2 + 4);
                char* d = &outstr2[old];
                memcpy(d, b2, n2); d += n2; *d++ = '\n';
                memcpy(d, s2, len2); d += len2; *d++ = '\n';
                memcpy(d, st2, t2); d += t2; *d++ = '\n';
                memcpy(d, q2, len2); d += len2; *d++ = '\n';
                if (len2 < L2) corr2->statRaw(s2, q2, L2, len2, false);
            }
            readPassed++;
        } else {
            // no post-filter record for either mate: subtract both in full (DeltaGuard)
            corr1->statRaw(s1, q1, L1, 0, true);
            corr2->statRaw(s2, q2, L2, 0, true);
        }
        if (!raw1) { recycleToPool1(tid, leftPack->data[p]); leftPack->data[p] = NULL; }
        if (!raw2) { recycleToPool2(tid, rightPack->data[p]); rightPack->data[p] = NULL; }
    }
    if (run1Len) outstr1.append(run1, run1Len);
    if (run2Len) outstr2.append(run2, run2Len);
}

bool PairEndProcessor::processPairEnd(ReadPack* leftPack, ReadPack* rightPack, ThreadConfig* config){
    fastpPhaseQos(0);
    if(leftPack->count != rightPack->count) {
        cerr << endl;
        cerr << "WARNING: different read numbers of the " << mPackProcessedCounter << " pack" << endl;
        cerr << "Read1 pack size: " << leftPack->count << endl;
        cerr << "Read2 pack size: " << rightPack->count << endl;
        cerr << "Ignore the unmatched reads" << endl << endl;
        shouldStopReading = true;
    }
    int tid = config->getThreadId();
    // F1: the options are the default set and both packs come from the P1 reader (raw text, plus Read
    // objects for the few records its whole-record scan declined, e.g. at an input buffer boundary)
    bool rawFast = mRawFast && leftPack->count == rightPack->count && leftPack->recs && rightPack->recs
        && mDuplicate->deterministic();
    if (rawFast) {
        // a Read whose quality and sequence lengths differ (not produced by the reader) keeps the general loop
        for (int m = 0; m < 2 && rawFast; m++) {
            const ReadPack* pk = m ? rightPack : leftPack;
            for (int i = 0; i < pk->count; i++) {
                if (pk->recs[4 * (size_t)i + 1] != UINT32_MAX) continue;
                const Read* r = pk->data[i];
                if (!r || r->mQuality->size() != r->mSeq->size() || r->mSeq->size() > (size_t)INT32_MAX) { rawFast = false; break; }
            }
        }
    }
    (rawFast ? mF1RawPacks : mF1GeneralPacks).fetch_add(1, std::memory_order_relaxed);
    if (!rawFast) {
    if (leftPack->recs) materializePack(leftPack, tid);
    if (rightPack->recs) materializePack(rightPack, tid);
    }
    // baseline evaluates insert size only in "thread 0", i.e. packs with index % W == 0
    const bool isizeRole = (g_fastp_pack_seq >= 0) ? (g_fastp_pack_seq % mOptions->thread == 0)
                                                   : (config->getThreadId() == 0);

    // build output on stack strings, move to heap only when handing off to writers
    string outstr1, outstr2, unpairedOut1, unpairedOut2;
    string singleOutput, mergedOutput, failedOut, overlappedOut;
    // reserve capacity for main outputs to avoid repeated reallocation; candidate: from the input record
    // bytes the reader counted (outputs are at most that unless reads grow, e.g. UMI names; then the string
    // grows as before)
    const size_t estimatedCapacity = leftPack->count * 320;
    outstr1.reserve(leftPack->bytes ? leftPack->bytes + 64 : estimatedCapacity);
    outstr2.reserve(rightPack->bytes ? rightPack->bytes + 64 : estimatedCapacity);

    int readPassed = 0;
    int mergedCount = 0;
    // Exact fast duplication path: hash all original pairs of this pack first (order-free),
    // then apply Bloom updates in the original per-pair order with prefetching.
    const int packPairs = min(leftPack->count, rightPack->count);
    static const bool kFastDupOff = getenv("FASTP_DISABLE_FASTDUP") != NULL;
    const bool fastDup = mDuplicate && mDuplicate->fastSupported() && !kFastDupOff && !mDuplicate->deterministic();
    vector<uint32> dupH0, dupH1;
    uint64 dupTotal = 0, dupHits = 0;
    const bool detDup = mDuplicate && mDuplicate->deterministic();
    // deterministic dup: hashes are computed per pair right after the pre-filter statistics (bases in cache)
    uint32* detHash = NULL;
    long detPackIdx = -1;
    if (detDup) {
        static thread_local long sStaticPackCount = 0;
        detPackIdx = (g_fastp_pack_seq >= 0) ? g_fastp_pack_seq : (long)tid + (sStaticPackCount++) * mOptions->thread;
        detHash = new uint32[2 * (size_t)packPairs + 1];
    } else if (fastDup) {
        dupH0.resize(packPairs); dupH1.resize(packPairs);
        for (int p = 0; p < packPairs; p++)
            mDuplicate->hashPairFast(leftPack->data[p], rightPack->data[p], &dupH0[p], &dupH1[p]);
    }
    // candidate: staged software prefetch of upcoming reads (Read object -> string object -> bases/quals);
    // these strings were just written by the reader thread on another core
    const int pfN = min(leftPack->count, rightPack->count);
    #define FASTP_PF_STR(sp) do { const string* s_ = (sp); __builtin_prefetch(s_->data()); __builtin_prefetch(s_->data() + 64); __builtin_prefetch(s_->data() + 128); } while (0)
    if (rawFast)
        processRawLoop(leftPack, rightPack, config, tid, isizeRole, outstr1, outstr2, detHash, packPairs, readPassed);
    else
    for(int p=0;p<leftPack->count && p<rightPack->count;p++){
        if (p + 6 < pfN) { __builtin_prefetch(leftPack->data[p + 6]); __builtin_prefetch(rightPack->data[p + 6]); }
        if (p + 4 < pfN) { Read* a = leftPack->data[p + 4]; Read* b = rightPack->data[p + 4];
                           __builtin_prefetch(a->mSeq); __builtin_prefetch(a->mQuality); __builtin_prefetch(b->mSeq); __builtin_prefetch(b->mQuality); }
        if (p + 2 < pfN) { Read* a = leftPack->data[p + 2]; Read* b = rightPack->data[p + 2];
                           FASTP_PF_STR(a->mSeq); FASTP_PF_STR(a->mQuality); FASTP_PF_STR(b->mSeq); FASTP_PF_STR(b->mQuality); }
        Read* or1 = leftPack->data[p];
        Read* or2 = rightPack->data[p];

        int lowQualNum1 = 0;
        int nBaseNum1 = 0;
        int lowQualNum2 = 0;
        int nBaseNum2 = 0;

        // stats the original read before trimming
        config->getPreStats1()->statRead(or1);
        config->getPreStats2()->statRead(or2);
        // candidate delta statistics: snapshot originals; on every exit path, mates without a
        // post-filter record are subtracted in full (they are in pre but not in post).
        // P1b: the original sequence/quality of a record built from the pack's raw text are those raw bytes
        // (nothing changes a read between the pre-filter statistics above and this point), so they are
        // used in place of snapshot copies; other records are snapshotted as before
        struct DeltaGuard {
            Stats* c1; Stats* c2; bool active; bool done1; bool done2;
            const char* s1; const char* q1; int l1; const char* s2; const char* q2; int l2;
            ~DeltaGuard() {
                if (!active) return;
                if (!done1) c1->statRaw(s1, q1, l1, 0, true);
                if (!done2) c2->statRaw(s2, q2, l2, 0, true);
            }
        };
        static thread_local std::string snapS1, snapQ1, snapS2, snapQ2;
        DeltaGuard dg = {NULL, NULL, false, false, false, NULL, NULL, 0, NULL, NULL, 0};
        if (mDeltaStats) {
            const uint32_t* rr1 = leftPack->recs ? leftPack->recs + 4 * (size_t)p : NULL;
            const uint32_t* rr2 = rightPack->recs ? rightPack->recs + 4 * (size_t)p : NULL;
            if (rr1 && rr1[1] != UINT32_MAX) {
                const char* b = leftPack->raw + rr1[0];
                dg.s1 = b + rr1[1] + 1; dg.q1 = b + rr1[1] + 1 + rr1[2] + 1 + rr1[3] + 1; dg.l1 = (int)rr1[2];
            } else {
                snapS1.assign(*or1->mSeq); snapQ1.assign(*or1->mQuality);
                dg.s1 = snapS1.data(); dg.q1 = snapQ1.data(); dg.l1 = (int)snapS1.size();
            }
            if (rr2 && rr2[1] != UINT32_MAX) {
                const char* b = rightPack->raw + rr2[0];
                dg.s2 = b + rr2[1] + 1; dg.q2 = b + rr2[1] + 1 + rr2[2] + 1 + rr2[3] + 1; dg.l2 = (int)rr2[2];
            } else {
                snapS2.assign(*or2->mSeq); snapQ2.assign(*or2->mQuality);
                dg.s2 = snapS2.data(); dg.q2 = snapQ2.data(); dg.l2 = (int)snapS2.size();
            }
            dg.c1 = mCorr1[tid]; dg.c2 = mCorr2[tid]; dg.active = true;
        }

        // handling the duplication profiling
        bool dedupOut = false;
        if(detDup) {
            // flags are only needed for dedup output, which disables deterministic mode
            mDuplicate->hashPairFast(or1, or2, &detHash[p], &detHash[packPairs + p]);
        } else if(fastDup) {
            if (p + 16 < packPairs) mDuplicate->prefetchFast(dupH0[p + 16], dupH1[p + 16]);
            bool isDup = mDuplicate->applyFast(dupH0[p], dupH1[p]);
            dupTotal++;
            if (isDup) dupHits++;
            if(mOptions->duplicate.dedup && isDup)
                dedupOut = true;
        } else if(mDuplicate) {
            bool isDup = mDuplicate->checkPair(or1, or2);
            if(mOptions->duplicate.dedup && isDup)
                dedupOut = true;
        }

        // filter by index
        if(mOptions->indexFilter.enabled && mFilter->filterByIndex(or1, or2)) {
            recycleToPool1(tid, or1);
            or1 = NULL;
            recycleToPool2(tid, or2);
            or2 = NULL;
            continue;
        }

        // fix MGI
        if(mOptions->fixMGI) {
            or1->fixMGI();
            or2->fixMGI();
        }
        // umi processing
        if(mOptions->umi.enabled)
            mUmiProcessor->process(or1, or2);

        // trim in head and tail, and apply quality cut in sliding window
        int frontTrimmed1 = 0;
        int frontTrimmed2 = 0;
        Read* r1 = mFilter->trimAndCut(or1, mOptions->trim.front1, mOptions->trim.tail1, frontTrimmed1);
        Read* r2 = mFilter->trimAndCut(or2, mOptions->trim.front2, mOptions->trim.tail2, frontTrimmed2);

        if(r1 != NULL && r2!=NULL) {
            if(mOptions->polyGTrim.enabled)
                PolyX::trimPolyG(r1, r2, config->getFilterResult(), mOptions->polyGTrim.minLen);
        }
        bool isizeEvaluated = false;
        bool isAdapterDimer = false;

        // Cache overlap result: compute once, reuse for adapter trimming, correction, isize, and merge
        OverlapResult ov = {};
        bool ovComputed = false;
        if(r1 != NULL && r2!=NULL && (mOptions->adapter.enabled || mOptions->correction.enabled || isizeRole || mOptions->merge.enabled)){
            ov = OverlapAnalysis::analyze(r1, r2, mOptions->overlapDiffLimit, mOptions->overlapRequire, mOptions->overlapDiffPercentLimit/100.0);
            ovComputed = true;
        }

        if(r1 != NULL && r2!=NULL && (mOptions->adapter.enabled || mOptions->correction.enabled)){
            // For gap-aware adapter trimming, compute a separate overlap if needed
            OverlapResult ovForAdapter = mOptions->adapter.allowGapOverlapTrimming
                ? OverlapAnalysis::analyze(r1, r2, mOptions->overlapDiffLimit, mOptions->overlapRequire, mOptions->overlapDiffPercentLimit/100.0, true)
                : ov;
            // we only use thread 0 to evaluate ISIZE
            if(isizeRole) {
                statInsertSize(r1, r2, ov, frontTrimmed1, frontTrimmed2);
                isizeEvaluated = true;
            }
            if(mOptions->correction.enabled && !ovForAdapter.hasGap) {
                // no gap allowed for overlap correction
                BaseCorrector::correctByOverlapAnalysis(r1, r2, config->getFilterResult(), ovForAdapter);
            }
            if(mOptions->adapter.enabled) {
                bool trimmed = AdapterTrimmer::trimByOverlapAnalysis(r1, r2, config->getFilterResult(), ovForAdapter, frontTrimmed1, frontTrimmed2);
                bool trimmed1 = trimmed;
                bool trimmed2 = trimmed;
                if(!trimmed){
                    if(mOptions->adapter.hasSeqR1)
                        trimmed1 = AdapterTrimmer::trimBySequence(r1, config->getFilterResult(), mOptions->adapter.sequence, false);
                    if(mOptions->adapter.hasSeqR2)
                        trimmed2 = AdapterTrimmer::trimBySequence(r2, config->getFilterResult(), mOptions->adapter.sequenceR2, true);
                }
                if(mOptions->adapter.hasFasta) {
                    trimmed1 |= AdapterTrimmer::trimByMultiSequences(r1, config->getFilterResult(), mOptions->adapter.seqsInFasta, false);
                    trimmed2 |= AdapterTrimmer::trimByMultiSequences(r2, config->getFilterResult(), mOptions->adapter.seqsInFasta, true);
                }

                if(trimmed1 )
                    config->getFilterResult()->incTrimmedAdapterRead(1);
                if(trimmed2 )
                    config->getFilterResult()->incTrimmedAdapterRead(1);


                // Check for adapter dimer: both reads shorter than threshold after adapter trimming
                // AND adapters were detected in at least one of the reads (requires evidence)
                if(r1 != NULL && r2 != NULL && (trimmed1 || trimmed2) &&
                   r1->length() <= mOptions->adapter.dimerMaxLen &&
                   r2->length() <= mOptions->adapter.dimerMaxLen) {
                    isAdapterDimer = true;
                }
            }
        }

        if(r1 != NULL && r2!=NULL && mOverlappedWriter) {
            OverlapResult ovForOverlapped = OverlapAnalysis::analyze(r1, r2, mOptions->overlapDiffLimit, mOptions->overlapRequire, 0);
            if(ovForOverlapped.overlapped) {
                Read* overlappedRead = new Read(new string(*r1->mName), new string(r1->mSeq->substr(max(0,ovForOverlapped.offset)), ovForOverlapped.overlap_len), new string(*r1->mStrand), new string(r1->mQuality->substr(max(0,ovForOverlapped.offset)), ovForOverlapped.overlap_len));
                overlappedRead->appendToString(&overlappedOut);
                recycleToPool1(tid, overlappedRead);
            }
        }

        if(isizeRole && !isizeEvaluated && r1 != NULL && r2!=NULL) {
            if(!ovComputed) {
                ov = OverlapAnalysis::analyze(r1, r2, mOptions->overlapDiffLimit, mOptions->overlapRequire, mOptions->overlapDiffPercentLimit/100.0);
                ovComputed = true;
            }
            statInsertSize(r1, r2, ov, frontTrimmed1, frontTrimmed2);
            isizeEvaluated = true;
        }

        if(r1 != NULL && r2!=NULL) {
            if(mOptions->polyXTrim.enabled)
                PolyX::trimPolyX(r1, r2, config->getFilterResult(), mOptions->polyXTrim.minLen);
        }

        if(r1 != NULL && r2!=NULL) {
            if( mOptions->trim.maxLen1 > 0 && mOptions->trim.maxLen1 < r1->length())
                r1->resize(mOptions->trim.maxLen1);
            if( mOptions->trim.maxLen2 > 0 && mOptions->trim.maxLen2 < r2->length())
                r2->resize(mOptions->trim.maxLen2);
        }

        Read* merged = NULL;
        // merging mode
        bool mergeProcessed = false;
        if(mOptions->merge.enabled && r1 && r2) {
            // Always recompute overlap on post-trim reads for merge (fixes #675)
            ov = OverlapAnalysis::analyze(r1, r2, mOptions->overlapDiffLimit, mOptions->overlapRequire, mOptions->overlapDiffPercentLimit/100.0);
            ovComputed = true;
            if(ov.overlapped) {
                merged = OverlapAnalysis::merge(r1, r2, ov);
                int result = mFilter->passFilter(merged);
                config->addFilterResult(result, 2);
                if(result == PASS_FILTER) {
                    merged->appendToString(&mergedOutput);
                    config->getPostStats1()->statRead(merged);
                    readPassed++;
                    mergedCount++;
                }
                recycleToPool1(tid, merged);
                mergeProcessed = true;
            } else if(mOptions->merge.includeUnmerged){
                int result1 = mFilter->passFilter(r1);
                int result2 = mFilter->passFilter(r2);

                if(isAdapterDimer) {
                    result1 = FAIL_ADAPTER_DIMER;
                    result2 = FAIL_ADAPTER_DIMER;
                }

                config->addFilterResult(result1, 1);
                if(result1 == PASS_FILTER && !dedupOut) {
                    r1->appendToString(&mergedOutput);
                    config->getPostStats1()->statRead(r1);
                }

                config->addFilterResult(result2, 1);
                if(result2 == PASS_FILTER && !dedupOut) {
                    r2->appendToString(&mergedOutput);
                    config->getPostStats1()->statRead(r2);
                }
                if(result1 == PASS_FILTER && result2 == PASS_FILTER )
                    readPassed++;
                mergeProcessed = true;
            }
        }

        if(!mergeProcessed) {

            int result1 = mFilter->passFilter(r1);
            int result2 = mFilter->passFilter(r2);

            if(isAdapterDimer) {
                result1 = FAIL_ADAPTER_DIMER;
                result2 = FAIL_ADAPTER_DIMER;
            }

            config->addFilterResult(max(result1, result2), 2);

            if(!dedupOut) {

                if( r1 != NULL &&  result1 == PASS_FILTER && r2 != NULL && result2 == PASS_FILTER ) {
                    bool rawSame1 = false, rawSame2 = false;   // O2: true when the read equals its raw record

                    if(mOptions->outputToSTDOUT && !mOptions->merge.enabled) {
                        r1->appendToString(&singleOutput);
                        r2->appendToString(&singleOutput);
                    } else {
                        rawSame1 = fastp_append_raw_if_unchanged(r1, leftPack, p, &outstr1);
                        if (!rawSame1) r1->appendToString(&outstr1);
                        rawSame2 = fastp_append_raw_if_unchanged(r2, rightPack, p, &outstr2);
                        if (!rawSame2) r2->appendToString(&outstr2);
                    }

                    // stats the read after filtering
                    if(!mOptions->merge.enabled) {
                        if (mDeltaStats) {
                            Read* rr[2] = {r1, r2};
                            const char* ss[2] = {dg.s1, dg.s2};
                            const char* qq[2] = {dg.q1, dg.q2};
                            const int sl[2] = {dg.l1, dg.l2};
                            Stats* cc[2] = {mCorr1[tid], mCorr2[tid]};
                            Stats* pp[2] = {config->getPostStats1(), config->getPostStats2()};
                            const bool same[2] = {rawSame1, rawSame2};
                            for (int m = 0; m < 2; m++) {
                                // O2: a read equal to its raw record has len == L and identical bases and
                                // qualities, for which the comparison below changes nothing
                                if (same[m]) continue;
                                int len = rr[m]->length();
                                int L = sl[m];
                                if (len <= L && memcmp(rr[m]->mSeq->data(), ss[m], len) == 0
                                             && memcmp(rr[m]->mQuality->data(), qq[m], len) == 0) {
                                    // final read is a prefix of the original: remove only the trimmed tail
                                    if (len < L)
                                        cc[m]->statRaw(ss[m], qq[m], L, len, false);
                                } else {
                                    cc[m]->statRaw(ss[m], qq[m], L, 0, true);
                                    pp[m]->statRead(rr[m]);
                                }
                            }
                            dg.done1 = true; dg.done2 = true;
                        } else {
                            config->getPostStats1()->statRead(r1);
                            config->getPostStats2()->statRead(r2);
                        }
                    }

                    readPassed++;
                } else if( r1 != NULL &&  result1 == PASS_FILTER) {
                    if(mUnpairedLeftWriter) {
                        r1->appendToString(&unpairedOut1);
                        if(mFailedWriter)
                            or2->appendToStringWithTag(&failedOut, FAILED_TYPES[result2]);
                    } else {
                        if(mFailedWriter) {
                            or1->appendToStringWithTag(&failedOut, "paired_read_is_failing");
                            or2->appendToStringWithTag(&failedOut, FAILED_TYPES[result2]);
                        }
                    }
                } else if( r2 != NULL && result2 == PASS_FILTER) {
                    if(mUnpairedRightWriter) {
                        r2->appendToString(&unpairedOut2);
                        if(mFailedWriter)
                            or1->appendToStringWithTag(&failedOut,FAILED_TYPES[result1]);
                    } else if(mUnpairedLeftWriter) {
                        r2->appendToString(&unpairedOut1);
                        if(mFailedWriter)
                            or1->appendToStringWithTag(&failedOut,FAILED_TYPES[result1]);
                    }  else {
                        if(mFailedWriter) {
                            or1->appendToStringWithTag(&failedOut, FAILED_TYPES[result1]);
                            or2->appendToStringWithTag(&failedOut, "paired_read_is_failing");
                        }
                    }
                }
            }
        }

        // if no trimming applied, r1 should be identical to or1
        if(r1 != or1 && r1 != NULL) {
            recycleToPool1(tid, r1);
            r1 = NULL;
        }
        // if no trimming applied, r1 should be identical to or1
        if(r2 != or2 && r2 != NULL) {
            recycleToPool2(tid, r2);
            r2 = NULL;
        }

        if(or1) {
            recycleToPool1(tid, or1);
            or1 = NULL;
        }
        if(or2) {
            recycleToPool2(tid, or2);
            or2 = NULL;
        }
    }

	if(mOptions->split.enabled) {
        // split output by each worker thread
        if(!mOptions->out1.empty())
            config->getWriter1()->writeString(outstr1);
        if(!mOptions->out2.empty())
            config->getWriter2()->writeString(outstr2);
    }

    if(mMergedWriter) {
        // move to heap for writer thread ownership
        mMergedWriter->input(tid, new string(std::move(mergedOutput)));
    }

    if(mFailedWriter) {
        mFailedWriter->input(tid, new string(std::move(failedOut)));
    }

    if(mOverlappedWriter) {
        mOverlappedWriter->input(tid, new string(std::move(overlappedOut)));
    }

    // normal output by left/right writer thread
    fastpPhaseQos(1);
    if(mRightWriter && mLeftWriter) {
        // write PE - move to heap for writer thread ownership
        mLeftWriter->input(tid, new string(std::move(outstr1)));
        mRightWriter->input(tid, new string(std::move(outstr2)));
    } else if(mLeftWriter) {
        if(mOptions->merge.enabled && mOptions->outputToSTDOUT) {
            // in merge+stdout mode, merged reads are buffered in mergedOutput
            mLeftWriter->input(tid, new string(std::move(mergedOutput)));
        } else {
            // write singleOutput
            mLeftWriter->input(tid, new string(std::move(singleOutput)));
        }
    }
    // output unpaired reads
    if(mUnpairedLeftWriter && mUnpairedRightWriter) {
        mUnpairedLeftWriter->input(tid, new string(std::move(unpairedOut1)));
        mUnpairedRightWriter->input(tid, new string(std::move(unpairedOut2)));
    } else if(mUnpairedLeftWriter) {
        mUnpairedLeftWriter->input(tid, new string(std::move(unpairedOut1)));
    }

    if (fastDup)
        mDuplicate->addCounts(dupTotal, dupHits);
    if (detDup)
        mDuplicate->storePack(detPackIdx, detHash, packPairs);

    if(mOptions->split.byFileLines)
        config->markProcessed(readPassed);
    else
        config->markProcessed(leftPack->count);

    if(mOptions->merge.enabled) {
        config->addMergedPairs(mergedCount);
    }

    // stack strings auto-cleanup - no manual delete needed

    if (leftPack->recs) { giveRaw(leftPack->raw, leftPack->rawCap); delete[] leftPack->recs; }
    if (rightPack->recs) { giveRaw(rightPack->raw, rightPack->rawCap); delete[] rightPack->recs; }
    delete[] leftPack->data;
    delete[] rightPack->data;
    delete leftPack;
    delete rightPack;

    mPackProcessedCounter.fetch_add(1, std::memory_order_release);
    mBackpressureCV.notify_all();

    return true;
}

void PairEndProcessor::statInsertSize(Read* r1, Read* r2, OverlapResult& ov, int frontTrimmed1, int frontTrimmed2) {
    int isize = mOptions->insertSizeMax;
    if(ov.overlapped) {
        if(ov.offset > 0)
            isize = r1->length() + r2->length() - ov.overlap_len + frontTrimmed1 + frontTrimmed2;
        else
            isize = ov.overlap_len + frontTrimmed1 + frontTrimmed2;
    }

    if(isize > mOptions->insertSizeMax)
        isize = mOptions->insertSizeMax;

    mInsertSizeHist[isize]++;
}

void PairEndProcessor::readerTask(bool isLeft)
{
    fastpRoleQos("FASTP_QOS_R");
    if(mOptions->verbose) {
        if(isLeft)
            loginfo("start to load data of read1");
        else
            loginfo("start to load data of read2");
    }
    long lastReported = 0;
    int slept = 0;
    long readNum = 0;
    bool splitSizeReEvaluated = false;
    Read** data = new Read*[PACK_SIZE];
    memset(data, 0, sizeof(Read*)*PACK_SIZE);
    // BGZF decompress thread budget per reader:
    // (total CPU cores - worker threads - reader threads - writer threads) / number of gz inputs
    int cpus = std::thread::hardware_concurrency();
    int existingThreads = mOptions->thread + 4;  // workers + 2 readers + 2 writers
    int gzInputs = (ends_with(mOptions->in1, ".gz") ? 1 : 0) + (ends_with(mOptions->in2, ".gz") ? 1 : 0);
    int bgzfBudget = 0;
    if (gzInputs > 0)
        bgzfBudget = std::max(1, ((int)cpus - existingThreads) / gzInputs);

    FastqReader* reader = NULL;
    if(isLeft) {
        reader = new FastqReader(mOptions->in1, true, mOptions->phred64, bgzfBudget);
        if (!mP1) reader->setReadPool(mLeftReadPool);
    }
    else {
        reader = new FastqReader(mOptions->in2, true, mOptions->phred64, bgzfBudget);
        if (!mP1) reader->setReadPool(mRightReadPool);
    }
    // candidate: in dynamic mode the no-op pwrite writer threads are not created, and their two
    // OS-thread slots are used by one inflate thread per mate (thread total stays at baseline's).
    if (mDynamic && !getenv("FASTP_DISABLE_ASYNC_INFLATE"))
        reader->startAsyncInflate();

    int count=0;
    size_t packBytes = 0;
    bool needToBreak = false;
    char* p1Raw = NULL; size_t p1Len = 0, p1Cap = 0; uint32_t* p1Recs = NULL;
    while(true){
        if(shouldStopReading)
            break;
        Read* read = NULL;
        bool p1Fast = false;
        if (mP1 && !needToBreak) {
            if (!p1Recs) { takeRaw(p1Raw, p1Cap); p1Len = 0; p1Recs = new uint32_t[4 * (size_t)PACK_SIZE]; }
            p1Fast = reader->scanFast(p1Raw, p1Len, p1Cap, p1Recs + 4 * (size_t)count);
        }
        if (!p1Fast)
            read = reader->read();
        if((!read && !p1Fast) || needToBreak){
            // the last pack
            ReadPack* pack = new ReadPack;
            pack->data = data;
            pack->count = count;
            pack->bytes = packBytes;
            pack->raw = p1Raw; pack->rawCap = p1Cap; pack->recs = p1Recs; p1Raw = NULL; p1Cap = 0; p1Recs = NULL;

            if(isLeft) {
                if (mDynamic) {
                    std::atomic<ReadPack*>& slot = mLeftRing[mLeftPackReadCounter % DYN_RING];
                    // the previous occupant (pack index - DYN_RING) must be taken first: wait, never overwrite
                    while (slot.load(std::memory_order_acquire) != NULL) {
                        std::unique_lock<std::mutex> lk(mBackpressureMtx);
                        mBackpressureCV.wait_for(lk, std::chrono::microseconds(200));
                    }
                    pack_publication::publish(slot, mLeftTag[mLeftPackReadCounter % DYN_RING],
                                              static_cast<long>(mLeftPackReadCounter), pack);
                    { std::lock_guard<std::mutex> lk(mBackpressureMtx); }
                } else
                    mLeftInputLists[mLeftPackReadCounter % mOptions->thread]->produce(pack);
                mLeftPackReadCounter++;
            } else {
                if (mDynamic) {
                    std::atomic<ReadPack*>& slot = mRightRing[mRightPackReadCounter % DYN_RING];
                    // the previous occupant (pack index - DYN_RING) must be taken first: wait, never overwrite
                    while (slot.load(std::memory_order_acquire) != NULL) {
                        std::unique_lock<std::mutex> lk(mBackpressureMtx);
                        mBackpressureCV.wait_for(lk, std::chrono::microseconds(200));
                    }
                    pack_publication::publish(slot, mRightTag[mRightPackReadCounter % DYN_RING],
                                              static_cast<long>(mRightPackReadCounter), pack);
                    { std::lock_guard<std::mutex> lk(mBackpressureMtx); }
                } else
                    mRightInputLists[mRightPackReadCounter % mOptions->thread]->produce(pack);
                mRightPackReadCounter++;
            }
            mBackpressureCV.notify_all();
            data = NULL;
            if(read) {
                delete read;
                read = NULL;
            }
            break;
        }
        if (p1Fast) {
            const uint32_t* r_ = p1Recs + 4 * (size_t)count;
            data[count] = NULL;
            packBytes += (size_t)r_[1] + r_[2] + r_[3] + r_[2] + 4;
        } else {
            data[count] = read;
            if (p1Recs) p1Recs[4 * (size_t)count + 1] = UINT32_MAX;   // P1b: no raw text for this record
            packBytes += read->mName->size() + read->mSeq->size() + read->mStrand->size() + read->mQuality->size() + 4;
        }
        count++;
        // configured to process only first N reads
        if(mOptions->readsToProcess >0 && count + readNum >= mOptions->readsToProcess) {
            needToBreak = true;
        }
        if(mOptions->verbose && count + readNum >= lastReported + 1000000) {
            lastReported = count + readNum;
            string msg;
            if(isLeft)
                msg = "Read1: ";
            else
                msg = "Read2: ";
            msg += "loaded " + to_string((lastReported/1000000)) + "M reads";
            loginfo(msg);
        }
        // a full pack
        if(count == PACK_SIZE || needToBreak){
            ReadPack* pack = new ReadPack;
            pack->data = data;
            pack->count = count;
            pack->bytes = packBytes;
            pack->raw = p1Raw; pack->rawCap = p1Cap; pack->recs = p1Recs; p1Raw = NULL; p1Cap = 0; p1Recs = NULL;
            packBytes = 0;
            
            if(isLeft) {
                if (mDynamic) {
                    std::atomic<ReadPack*>& slot = mLeftRing[mLeftPackReadCounter % DYN_RING];
                    // the previous occupant (pack index - DYN_RING) must be taken first: wait, never overwrite
                    while (slot.load(std::memory_order_acquire) != NULL) {
                        std::unique_lock<std::mutex> lk(mBackpressureMtx);
                        mBackpressureCV.wait_for(lk, std::chrono::microseconds(200));
                    }
                    pack_publication::publish(slot, mLeftTag[mLeftPackReadCounter % DYN_RING],
                                              static_cast<long>(mLeftPackReadCounter), pack);
                    { std::lock_guard<std::mutex> lk(mBackpressureMtx); }
                } else
                    mLeftInputLists[mLeftPackReadCounter % mOptions->thread]->produce(pack);
                mLeftPackReadCounter++;
            } else {
                if (mDynamic) {
                    std::atomic<ReadPack*>& slot = mRightRing[mRightPackReadCounter % DYN_RING];
                    // the previous occupant (pack index - DYN_RING) must be taken first: wait, never overwrite
                    while (slot.load(std::memory_order_acquire) != NULL) {
                        std::unique_lock<std::mutex> lk(mBackpressureMtx);
                        mBackpressureCV.wait_for(lk, std::chrono::microseconds(200));
                    }
                    pack_publication::publish(slot, mRightTag[mRightPackReadCounter % DYN_RING],
                                              static_cast<long>(mRightPackReadCounter), pack);
                    { std::lock_guard<std::mutex> lk(mBackpressureMtx); }
                } else
                    mRightInputLists[mRightPackReadCounter % mOptions->thread]->produce(pack);
                mRightPackReadCounter++;
            }
            mBackpressureCV.notify_all();

            //re-initialize data for next pack
            data = new Read*[PACK_SIZE];
            memset(data, 0, sizeof(Read*)*PACK_SIZE);
            // if the processor is far behind this reader, sleep and wait to limit memory usage
            {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                if(isLeft) {
                    while(mLeftPackReadCounter - mPackProcessedCounter.load(std::memory_order_acquire) > PACK_IN_MEM_LIMIT){
                        slept++;
                        mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                    }
                } else {
                    while(mRightPackReadCounter - mPackProcessedCounter.load(std::memory_order_acquire) > PACK_IN_MEM_LIMIT){
                        slept++;
                        mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                    }
                }
            }
            readNum += count;
            // if the writer threads are far behind this producer, sleep and wait
            // check this only when necessary
            if(readNum % (PACK_SIZE * PACK_IN_MEM_LIMIT) == 0 && mLeftWriter) {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                while( (mLeftWriter && mLeftWriter->bufferLength() > PACK_IN_MEM_LIMIT) || (mRightWriter && mRightWriter->bufferLength() > PACK_IN_MEM_LIMIT) ){
                    slept++;
                    mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                }
            }
            // reset count to 0
            count = 0;
            // re-evaluate split size
            // TODO: following codes are commented since it may cause threading related conflicts in some systems
            /*if(mOptions->split.needEvaluation && !splitSizeReEvaluated && readNum >= mOptions->split.size) {
                splitSizeReEvaluated = true;
                // greater than the initial evaluation
                if(readNum >= 1024*1024) {
                    size_t bytesRead;
                    size_t bytesTotal;
                    reader.getBytes(bytesRead, bytesTotal);
                    mOptions->split.size *=  (double)bytesTotal / ((double)bytesRead * (double) mOptions->split.number);
                    if(mOptions->split.size <= 0)
                        mOptions->split.size = 1;
                }
            }*/
        }
    }

    for(int t=0; t<mOptions->thread; t++) {
        if(isLeft)
            mLeftInputLists[t]->setProducerFinished();
        else
            mRightInputLists[t]->setProducerFinished();
    }
    {
        std::lock_guard<std::mutex> lk(mBackpressureMtx);
        if (isLeft) mLeftTotal.store((long)mLeftPackReadCounter, std::memory_order_release);
        else mRightTotal.store((long)mRightPackReadCounter, std::memory_order_release);
    }
    mBackpressureCV.notify_all();

    if(mOptions->verbose) {
        if(isLeft) {
            mLeftReaderFinished.store(true, std::memory_order_release);
            loginfo("Read1: loading completed with " + to_string(mLeftPackReadCounter) + " packs");
        }
        else {
            mRightReaderFinished.store(true, std::memory_order_release);
            loginfo("Read2: loading completed with " + to_string(mRightPackReadCounter) + " packs");
        }
    }
    

    // if the last data initialized is not used, free it
    if(data != NULL)
        delete[] data;
    if(reader != NULL)
        delete reader;
}

void PairEndProcessor::interleavedReaderTask()
{
    if(mOptions->verbose)
        loginfo("start to load data");
    long lastReported = 0;
    int slept = 0;
    long readNum = 0;
    bool splitSizeReEvaluated = false;
    Read** dataLeft = new Read*[PACK_SIZE];
    Read** dataRight = new Read*[PACK_SIZE];
    memset(dataLeft, 0, sizeof(Read*)*PACK_SIZE);
    memset(dataRight, 0, sizeof(Read*)*PACK_SIZE);
    FastqReaderPair reader(mOptions->in1, mOptions->in2, true, mOptions->phred64,true);
    int count=0;
    bool needToBreak = false;
    ReadPair* pair = new ReadPair();
    while(true){
        reader.read(pair);
        // TODO: put needToBreak here is just a WAR for resolve some unidentified dead lock issue 
        if(pair->eof() || needToBreak){
            // the last pack
            ReadPack* packLeft = new ReadPack;
            ReadPack* packRight = new ReadPack;
            packLeft->data = dataLeft;
            packRight->data = dataRight;
            packLeft->count = count;
            packRight->count = count;

            mLeftInputLists[mLeftPackReadCounter % mOptions->thread]->produce(packLeft);
            mLeftPackReadCounter++;

            mRightInputLists[mRightPackReadCounter % mOptions->thread]->produce(packRight);
            mRightPackReadCounter++;

            mBackpressureCV.notify_all();
            dataLeft = NULL;
            dataRight = NULL;
            break;
        }
        dataLeft[count] = pair->mLeft;
        dataRight[count] = pair->mRight;
        count++;
        // configured to process only first N reads
        if(mOptions->readsToProcess >0 && count + readNum >= mOptions->readsToProcess) {
            needToBreak = true;
        }
        if(mOptions->verbose && count + readNum >= lastReported + 1000000) {
            lastReported = count + readNum;
            string msg = "loaded " + to_string((lastReported/1000000)) + "M read pairs";
            loginfo(msg);
        }
        // a full pack
        if(count == PACK_SIZE || needToBreak){
            ReadPack* packLeft = new ReadPack;
            ReadPack* packRight = new ReadPack;
            packLeft->data = dataLeft;
            packRight->data = dataRight;
            packLeft->count = count;
            packRight->count = count;

            mLeftInputLists[mLeftPackReadCounter % mOptions->thread]->produce(packLeft);
            mLeftPackReadCounter++;

            mRightInputLists[mRightPackReadCounter % mOptions->thread]->produce(packRight);
            mRightPackReadCounter++;
            mBackpressureCV.notify_all();

            //re-initialize data for next pack
            dataLeft = new Read*[PACK_SIZE];
            dataRight = new Read*[PACK_SIZE];
            memset(dataLeft, 0, sizeof(Read*)*PACK_SIZE);
            memset(dataRight, 0, sizeof(Read*)*PACK_SIZE);
            // if the consumer is far behind this producer, sleep and wait to limit memory usage
            {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                while(mLeftPackReadCounter - mPackProcessedCounter.load(std::memory_order_acquire) > PACK_IN_MEM_LIMIT){
                    slept++;
                    mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                }
            }
            readNum += count;
            // if the writer threads are far behind this producer, sleep and wait
            // check this only when necessary
            if(readNum % (PACK_SIZE * PACK_IN_MEM_LIMIT) == 0 && mLeftWriter) {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                while( (mLeftWriter && mLeftWriter->bufferLength() > PACK_IN_MEM_LIMIT) || (mRightWriter && mRightWriter->bufferLength() > PACK_IN_MEM_LIMIT) ){
                    slept++;
                    mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                }
            }
            // reset count to 0
            count = 0;
            // re-evaluate split size
            // TODO: following codes are commented since it may cause threading related conflicts in some systems
            /*if(mOptions->split.needEvaluation && !splitSizeReEvaluated && readNum >= mOptions->split.size) {
                splitSizeReEvaluated = true;
                // greater than the initial evaluation
                if(readNum >= 1024*1024) {
                    size_t bytesRead;
                    size_t bytesTotal;
                    reader.mLeft->getBytes(bytesRead, bytesTotal);
                    mOptions->split.size *=  (double)bytesTotal / ((double)bytesRead * (double) mOptions->split.number);
                    if(mOptions->split.size <= 0)
                        mOptions->split.size = 1;
                }
            }*/
        }
    }

    delete pair;

    for(int t=0; t<mOptions->thread; t++) {
        mLeftInputLists[t]->setProducerFinished();
        mRightInputLists[t]->setProducerFinished();
    }
    mBackpressureCV.notify_all();

    if(mOptions->verbose) {
        loginfo("interleaved: loading completed with " + to_string(mLeftPackReadCounter) + " packs");
    }

    mLeftReaderFinished.store(true, std::memory_order_release);
    mRightReaderFinished.store(true, std::memory_order_release);

    // if the last data initialized is not used, free it
    if(dataLeft != NULL)
        delete[] dataLeft;
    if(dataRight != NULL)
        delete[] dataRight;
}

// F9 role placement (FASTP_ROLES=n, 0 < n < workers; off by default): the n highest-numbered workers run at utility
// QoS (macOS keeps them on E-cores while P-cores are busy) and only process packs: their gzip members go to a capped
// queue (WriterThread jobs). The other workers run at user-interactive QoS (P-cores first), take queued members oldest
// first before each new claim and while waiting, then process their own packs as before. Every member is still one
// libdeflate call on identical input deposited at its pack's sequence, so output bytes and order do not change.
static int f9RolesE(int workers) {
    static const int v = getenv("FASTP_ROLES") ? atoi(getenv("FASTP_ROLES")) : 0;
    return (v > 0 && v < workers) ? v : 0;
}
static void f9SetQos(qos_class_t q) {
    pthread_set_qos_class_self_np(q, 0);
    setiopolicy_np(IOPOL_TYPE_DISK, IOPOL_SCOPE_THREAD, IOPOL_IMPORTANT);
}

void PairEndProcessor::processorLoopDynamic(ThreadConfig* config) {
    const int tid = config->getThreadId();
    const int nE = f9RolesE(mOptions->thread);
    const bool erole = nE > 0 && tid >= mOptions->thread - nE;
    const bool prole = nE > 0 && !erole;
    if (nE > 0) {
        static std::once_flag capOnce;
        std::call_once(capOnce, [this]() {
            const char* c = getenv("FASTP_ROLES_CAP");
            WriterThread::setJobCap(c ? atoi(c) : 2 * mOptions->thread);
        });
        g_fastp_erole = erole;
        f9SetQos(erole ? QOS_CLASS_UTILITY : QOS_CLASS_USER_INTERACTIVE);
    }
    processorLoopDynamicInner(config, prole);
    // every worker empties the member queue before it finishes (an E-role worker may have queued its last members)
    if (nE > 0)
        while (WriterThread::drainOneJob(tid)) {}
    g_fastp_erole = false;
}

void PairEndProcessor::processorLoopDynamicInner(ThreadConfig* config, bool prole) {
    const int tid = config->getThreadId();
    // Any idle worker claims the next pack index; output order is restored by the writers'
    // ordered commit (sequence = pack index). Packs k with k % W == 0 keep the baseline
    // "thread 0" role (insert-size evaluation) regardless of which worker processes them.
    while (true) {
        if (prole)
            while (WriterThread::drainOneJob(tid)) {}
        long k = mNextClaim.fetch_add(1, std::memory_order_relaxed);
        const size_t index = k % DYN_RING;
        std::atomic<ReadPack*>& ls = mLeftRing[index];
        std::atomic<ReadPack*>& rs = mRightRing[index];
        const std::atomic<long>& leftGeneration = mLeftTag[index];
        const std::atomic<long>& rightGeneration = mRightTag[index];
        ReadPack* L = NULL;
        ReadPack* R = NULL;
        for (int spin = 0;; spin++) {
            if (!L && (L = pack_publication::peek(ls, leftGeneration, k))) {
                ls.store(NULL, std::memory_order_release);
                mBackpressureCV.notify_all();
            }
            if (!R && (R = pack_publication::peek(rs, rightGeneration, k))) {
                rs.store(NULL, std::memory_order_release);
                mBackpressureCV.notify_all();
            }
            if (L && R)
                break;
            long lt = mLeftTotal.load(std::memory_order_acquire);
            long rt = mRightTotal.load(std::memory_order_acquire);
            if ((lt >= 0 && k >= lt) || (rt >= 0 && k >= rt))
                return;   // no pair k exists (matches static mode: stop when either side is exhausted)
            if (spin < 64)
                continue;
            if (prole && WriterThread::drainOneJob(tid))
                continue;
            std::unique_lock<std::mutex> lk(mBackpressureMtx);
            if ((L || pack_publication::peek(ls, leftGeneration, k)) &&
                (R || pack_publication::peek(rs, rightGeneration, k)))
                continue;
            if (mLeftTotal.load() >= 0 || mRightTotal.load() >= 0)
                mBackpressureCV.wait_for(lk, std::chrono::microseconds(200));
            else
                mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
        }
        static thread_local std::vector<AdapterEvent> adLog;
        adLog.clear();
        g_adapterLog = &adLog;
        g_fastp_pack_seq = k;
        g_f9Packs[g_fastp_erole ? 1 : 0].fetch_add(1, std::memory_order_relaxed);
        processPairEnd(L, R, config);
        g_fastp_pack_seq = -1;
        g_adapterLog = NULL;
        {
            // replay this pack's adapter-map events into virtual thread k % W, in pack order
            int r = (int)(k % mOptions->thread);
            AdapterSeq& sq = mAdSeq[r];
            std::lock_guard<std::mutex> lk(sq.m);
            sq.pending[k].swap(adLog);
            while (!sq.pending.empty() && sq.pending.begin()->first == sq.next) {
                FilterResult* fr = mConfigs[r]->getFilterResult();
                std::vector<AdapterEvent>& evs = sq.pending.begin()->second;
                for (size_t i = 0; i < evs.size(); i++)
                    fr->replayAdapterEvent(evs[i]);
                sq.pending.erase(sq.pending.begin());
                sq.next += mOptions->thread;
            }
        }
    }
}

void PairEndProcessor::processorTask(ThreadConfig* config)
{
    fastpRoleQos("FASTP_QOS_W");
    SingleProducerSingleConsumerList<ReadPack*>* inputLeft = config->getLeftInput();
    SingleProducerSingleConsumerList<ReadPack*>* inputRight = config->getRightInput();
    if (mDynamic)
        processorLoopDynamic(config);
    while(!mDynamic) {
        if(config->canBeStopped()){
            break;
        }
        while(inputLeft->canBeConsumed() && inputRight->canBeConsumed()) {
            ReadPack* dataLeft = inputLeft->consume();
            ReadPack* dataRight = inputRight->consume();
            processPairEnd(dataLeft, dataRight, config);
        }
        if(inputLeft->isProducerFinished() && !inputLeft->canBeConsumed()) {
            break;
        } else if(inputRight->isProducerFinished() && !inputRight->canBeConsumed()) {
            break;
        } else {
            std::unique_lock<std::mutex> lk(mBackpressureMtx);
            mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
        }
    }
    inputLeft->setConsumerFinished();
    inputRight->setConsumerFinished();

    if (mDuplicate && mDuplicate->deterministic())
        mDuplicate->endPhase(config->getThreadId(), mOptions->thread);

    int finishedCount = mFinishedThreads.fetch_add(1, std::memory_order_release) + 1;
    if(mOptions->verbose) {
        string msg = "thread " + to_string(config->getThreadId() + 1) + " data processing completed";
        loginfo(msg);
    }

    if(finishedCount == mOptions->thread) {
        if(mLeftWriter)
            mLeftWriter->setInputCompleted();
        if(mRightWriter)
            mRightWriter->setInputCompleted();
        if(mUnpairedLeftWriter)
            mUnpairedLeftWriter->setInputCompleted();
        if(mUnpairedRightWriter)
            mUnpairedRightWriter->setInputCompleted();
        if(mMergedWriter)
            mMergedWriter->setInputCompleted();
        if(mFailedWriter)
            mFailedWriter->setInputCompleted();
        if(mOverlappedWriter)
            mOverlappedWriter->setInputCompleted();
    }
    
    if(mOptions->verbose) {
        string msg = "thread " + to_string(config->getThreadId() + 1) + " finished";
        loginfo(msg);
    }
}

void PairEndProcessor::writerTask(WriterThread* config)
{
    while(true) {
        if(config->isCompleted()){
            // last check for possible threading related issue
            config->output();
            break;
        }
        config->output();
    }

    if(mOptions->verbose) {
        string msg = config->getFilename() + " writer finished";
        loginfo(msg);
    }
}
