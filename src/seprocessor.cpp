#include "seprocessor.h"
#include "fastqreader.h"
#include <iostream>
#include <unistd.h>
#include <functional>
#include <thread>
#include <chrono>
#include <memory.h>
#include "util.h"
#include "jsonreporter.h"
#include "htmlreporter.h"
#include "adaptertrimmer.h"
#include "polyx.h"

SingleEndProcessor::SingleEndProcessor(Options* opt){
    mOptions = opt;
    mReaderFinished = false;
    mFinishedThreads = 0;
    mFilter = new Filter(opt);
    mUmiProcessor = new UmiProcessor(opt);
    mLeftWriter =  NULL;
    mFailedWriter = NULL;

    mDuplicate = NULL;
    if(mOptions->duplicate.enabled) {
        // F14: deterministic mode when eligible (no --dedup, accuracy level 1 geometry): hashes are stored per pack
        // and replayed in input order at the end, which equals the single-thread Bloom result; the 1 GB shared
        // Bloom buffer is then never allocated. Otherwise the unchanged shared Bloom filter is used.
        mDuplicate = new Duplicate(mOptions, !mOptions->duplicate.dedup && !getenv("FASTP_DISABLE_DETDUP"));
    }
    mDetDup = mDuplicate && mDuplicate->deterministic();
    mDeltaStats = false;
    mRawFast = false;

    mPackReadCounter = 0;
    mPackProcessedCounter = 0;

    mReadPool = new ReadPool(mOptions);
}

SingleEndProcessor::~SingleEndProcessor() {
    delete mFilter;
    if(mDuplicate) {
        delete mDuplicate;
        mDuplicate = NULL;
    }
    if(mReadPool) {
        delete mReadPool;
        mReadPool = NULL;
    }
    delete[] mInputLists;
    for (auto& b : mRawFree) free(b.first);
}

void SingleEndProcessor::initOutput() {
    if(!mOptions->failedOut.empty())
        mFailedWriter = new WriterThread(mOptions, mOptions->failedOut);
    if(mOptions->out1.empty() && !mOptions->outputToSTDOUT)
        return;
    mLeftWriter = new WriterThread(mOptions, mOptions->out1, mOptions->outputToSTDOUT);
}

void SingleEndProcessor::closeOutput() {
    if(mLeftWriter) {
        delete mLeftWriter;
        mLeftWriter = NULL;
    }
    if(mFailedWriter) {
        delete mFailedWriter;
        mFailedWriter = NULL;
    }
}

void SingleEndProcessor::initConfig(ThreadConfig* config) {
    if(mOptions->out1.empty())
        return;

    if(mOptions->split.enabled) {
        config->initWriterForSplit();
    }
}

bool SingleEndProcessor::process(){
    if(!mOptions->split.enabled)
        initOutput();

    mInputLists = new SingleProducerSingleConsumerList<ReadPack*>*[mOptions->thread];

    ThreadConfig** configs = new ThreadConfig*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        mInputLists[t] = new SingleProducerSingleConsumerList<ReadPack*>();
        configs[t] = new ThreadConfig(mOptions, t, false);
        configs[t]->setInputList(mInputLists[t]);
        initConfig(configs[t]);
    }

    // F20: the only part of a read's statistics that depends on more than its bases and qualities is the
    // overrepresentation sampling (every N-th read of each Stats object), so delta statistics require it off
    mDeltaStats = !mOptions->overRepAnalysis.enabled && !getenv("FASTP_DISABLE_DELTA_STATS");
    if (mDeltaStats) {
        for (int t = 0; t < mOptions->thread; t++)
            mCorr1.push_back(new Stats(mOptions, false));
    }
    // F22: exactly the option set for which processRawLoop() performs every step of the per-read loop in
    // processSingleEnd(); any other configuration keeps the unchanged loop and the unchanged reader. Steps the set
    // keeps: pre-filter statistics, deterministic duplication hashing, polyG tail trimming, adapter trimming by
    // sequence, the filters except low complexity, delta post-filter statistics and the main output.
    mRawFast = mDeltaStats && !mOptions->phred64
        && (mDuplicate == NULL || mDetDup) && !mOptions->duplicate.dedup
        && !mOptions->indexFilter.enabled && !mOptions->fixMGI && !mOptions->umi.enabled
        && mOptions->trim.front1 == 0 && mOptions->trim.tail1 == 0
        && !mOptions->qualityCut.enabledFront && !mOptions->qualityCut.enabledTail && !mOptions->qualityCut.enabledRight
        && !mOptions->polyXTrim.enabled
        // adapter.hasFasta is left uninitialized by the baseline when no adapter FASTA is given; the loop then calls
        // trimByMultiSequences() with an empty list, which does nothing (same condition as paired-end F1)
        && mOptions->adapter.seqsInFasta.empty()
        && mOptions->trim.maxLen1 <= 0
        && !mOptions->overRepAnalysis.enabled && !mOptions->complexityFilter.enabled
        && !mOptions->outputToSTDOUT && !mOptions->split.enabled && !mOptions->split.byFileLines
        && !_DEBUG
        && mLeftWriter && !mFailedWriter
        && !getenv("FASTP_DISABLE_F22");

    // F14: AW1 for this run's gzip pwrite writers, enabled before any worker starts; drained by the loop below
    std::vector<WriterThread*> awWriters;
    if (getenv("FASTP_DISABLE_AW1") == NULL) {
        WriterThread* all[] = {mLeftWriter, mFailedWriter};
        for (WriterThread* w : all)
            if (w && w->isPwriteMode()) { w->enableAsync(); awWriters.push_back(w); }
    }

    std::thread readerThread(std::bind(&SingleEndProcessor::readerTask, this));

    std::thread** threads = new thread*[mOptions->thread];
    for(int t=0; t<mOptions->thread; t++){
        threads[t] = new std::thread(std::bind(&SingleEndProcessor::processorTask, this, configs[t]));
    }

    std::thread* leftWriterThread = NULL;
    std::thread* failedWriterThread = NULL;
    if(mLeftWriter)
        leftWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mLeftWriter));
    if(mFailedWriter)
        failedWriterThread = new std::thread(std::bind(&SingleEndProcessor::writerTask, this, mFailedWriter));

    // F14 AW1: the main thread performs the workers' queued output writes until every worker has finished and
    // nothing is queued (the last worker's setInputCompleted() waits for those writes). Same loop as paired-end.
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

    readerThread.join();
    for(int t=0; t<mOptions->thread; t++){
        threads[t]->join();
    }

    if(!mOptions->split.enabled) {
        if(leftWriterThread)
            leftWriterThread->join();
        if(failedWriterThread)
            failedWriterThread->join();
    }

    if (getenv("FASTP_F22_STATS"))
        fprintf(stderr, "F22: rawFast=%d raw packs %ld general packs %ld\n", (int)mRawFast, mF22RawPacks.load(), mF22GeneralPacks.load());

    if(mOptions->verbose)
        loginfo("start to generate reports\n");

    // merge stats and read filter results
    vector<Stats*> preStats;
    vector<Stats*> postStats;
    vector<FilterResult*> filterResults;
    for(int t=0; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
        filterResults.push_back(configs[t]->getFilterResult());
    }
    Stats* finalPreStats = Stats::merge(preStats);
    Stats* finalPostStats = mDeltaStats ? Stats::mergeFullBuffer(postStats) : Stats::merge(postStats);
    if (mDeltaStats) {
        // F20: post = pre + extra - corrections (all integer counters are sums over reads), exactly as paired-end
        Stats* corr = Stats::mergeFullBuffer(mCorr1);
        Stats* d = Stats::combineDelta(finalPreStats, finalPostStats, corr);
        delete finalPostStats; delete corr;
        finalPostStats = d;
        for (size_t t = 0; t < mCorr1.size(); t++) delete mCorr1[t];
        mCorr1.clear();
    }
    FilterResult* finalFilterResult = FilterResult::merge(filterResults);

    // read filter results to the first thread's
    for(int t=1; t<mOptions->thread; t++){
        preStats.push_back(configs[t]->getPreStats1());
        postStats.push_back(configs[t]->getPostStats1());
    }

    cerr << "Read1 before filtering:"<<endl;
    finalPreStats->print();
    cerr << endl;
    cerr << "Read1 after filtering:"<<endl;
    finalPostStats->print();

    cerr << endl;
    cerr << "Filtering result:"<<endl;
    finalFilterResult->print();

    double dupRate = 0.0;
    if(mOptions->duplicate.enabled) {
        dupRate = mDuplicate->getDupRate();
        cerr << endl;
        cerr << "Duplication rate (may be overestimated since this is SE data): " << dupRate * 100.0 << "%" << endl;
    }

    // make JSON report
    JsonReporter jr(mOptions);
    jr.setDup(dupRate);
    jr.report(finalFilterResult, finalPreStats, finalPostStats);

    // make HTML report
    HtmlReporter hr(mOptions);
    hr.setDup(dupRate);
    hr.report(finalFilterResult, finalPreStats, finalPostStats);

    // clean up
    for(int t=0; t<mOptions->thread; t++){
        delete threads[t];
        threads[t] = NULL;
        delete configs[t];
        configs[t] = NULL;
    }

    delete finalPreStats;
    delete finalPostStats;
    delete finalFilterResult;

    delete[] threads;
    delete[] configs;

    if(leftWriterThread)
        delete leftWriterThread;
    if(failedWriterThread)
        delete failedWriterThread;

    if(!mOptions->split.enabled)
        closeOutput();

    return true;
}

void SingleEndProcessor::recycleToPool(int tid, Read* r) {
    // failed to recycle, then delete it
    if(!mReadPool->input(tid, r))
        delete r;
}

void SingleEndProcessor::takeRaw(char*& raw, size_t& cap) {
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

void SingleEndProcessor::giveRaw(char* raw, size_t cap) {
    if (!raw) return;
    std::lock_guard<std::mutex> lk(mRawMtx);
    mRawFree.push_back(std::make_pair(raw, cap));
}

// F22: builds exactly the strings read()'s whole-record fast path assigns: name, sequence, strand, quality
void SingleEndProcessor::materializePack(ReadPack* pack) {
    for (int i = 0; i < pack->count; i++) {
        if (pack->data[i]) continue;
        const uint32_t* r = pack->recs + 4 * (size_t)i;
        const char* b = pack->raw + r[0];
        const size_t l0 = r[1], l1 = r[2], l2 = r[3];
        Read* rd = new Read(new string(), new string(), new string(), new string(), false);
        rd->mName->assign(b, l0);
        rd->mSeq->assign(b + l0 + 1, l1);
        rd->mStrand->assign(b + l0 + 1 + l1 + 1, l2);
        rd->mQuality->assign(b + l0 + 1 + l1 + 1 + l2 + 1, l1);
        pack->data[i] = rd;
    }
}

// F22: the per-read loop of processSingleEnd() for packs of raw-text records under the option set of mRawFast.
// With those options a read is only ever shortened at its tail (polyG, adapter), so the final read is a prefix of
// its raw sequence and quality and no Read object is needed. Every step below is the corresponding statement of the
// general loop, in the same order per Stats / FilterResult object; steps that the option set disables are omitted.
void SingleEndProcessor::processRawLoop(ReadPack* pack, ThreadConfig* config, int tid, string& outstr, uint32* detHash,
                                        int& readPassed) {
    Stats* const pre = config->getPreStats1();
    Stats* const corr = mCorr1[tid];
    FilterResult* const fr = config->getFilterResult();
    const bool adapterEnabled = mOptions->adapter.enabled;
    const bool hasSeqR1 = mOptions->adapter.hasSeqR1;
    const bool polyG = mOptions->polyGTrim.enabled;
    const int polyGMinLen = mOptions->polyGTrim.minLen;
    const int dimerMaxLen = mOptions->adapter.dimerMaxLen;
    // a pending run of consecutive unchanged records (contiguous in the pack's raw text), appended at once
    const char* run = NULL; size_t runLen = 0;
    const int count = pack->count;
    const uint32_t* rr = pack->recs;
    for (int p = 0; p < count; p++, rr += 4) {
        // name b (n bytes), sequence s and quality q (L bytes), strand st (t bytes); raw record text is
        // "name\nseq\nstrand\nqual\n", otherwise the Read's strings
        const char *b, *s, *st, *q;
        size_t n, t;
        int L;
        const bool raw = rr[1] != UINT32_MAX;
        if (raw) {
            b = pack->raw + rr[0]; n = rr[1]; L = (int)rr[2]; t = rr[3];
            s = b + n + 1; st = s + L + 1; q = st + t + 1;
        } else {
            const Read* r = pack->data[p];
            b = r->mName->data(); n = r->mName->size(); s = r->mSeq->data(); L = (int)r->mSeq->size();
            st = r->mStrand->data(); t = r->mStrand->size(); q = r->mQuality->data();
        }

        // stats the original read before trimming
        pre->statReadRaw(s, q, L);

        // handling the duplication profiling
        if (mDetDup)
            mDuplicate->hashReadFastRaw(s, L, &detHash[p], &detHash[count + p]);

        int len = L;
        if (polyG)
            len = PolyX::polyGTrimmedLen(s, L, polyGMinLen);

        bool isAdapterDimer = false;
        if (adapterEnabled) {
            bool trimmed = false;
            if (hasSeqR1)
                trimmed = AdapterTrimmer::trimBySequenceRaw(s, len, fr, mOptions->adapter.sequence, false);
            if (trimmed)
                fr->incTrimmedAdapterRead(1);
            if (trimmed && len <= dimerMaxLen)
                isAdapterDimer = true;
        }

        int result = mFilter->passFilterRaw(s, q, len);
        if (isAdapterDimer)
            result = FAIL_ADAPTER_DIMER;
        config->addFilterResult(result, 1);

        if (result == PASS_FILTER) {
            if (raw && len == L) {
                const size_t sz = n + 1 + (size_t)L + 1 + t + 1 + (size_t)L + 1;
                if (run && run + runLen == b) runLen += sz;
                else { if (runLen) outstr.append(run, runLen); run = b; runLen = sz; }
            } else {
                if (runLen) { outstr.append(run, runLen); runLen = 0; }
                run = NULL;
                const size_t old = outstr.size();
                outstr.resize(old + n + (size_t)len + t + (size_t)len + 4);
                char* d = &outstr[old];
                memcpy(d, b, n); d += n; *d++ = '\n';
                memcpy(d, s, len); d += len; *d++ = '\n';
                memcpy(d, st, t); d += t; *d++ = '\n';
                memcpy(d, q, len); d += len; *d++ = '\n';
            }
            // delta statistics: the final read is a prefix of the original; a proper one loses its tail
            if (len < L)
                corr->statRaw(s, q, L, len, false);
            readPassed++;
        } else {
            // no post-filter record: subtract the read in full
            corr->statReadRaw(s, q, L);
        }
        if (!raw) { recycleToPool(tid, pack->data[p]); pack->data[p] = NULL; }
    }
    if (runLen) outstr.append(run, runLen);
}

bool SingleEndProcessor::processSingleEnd(ReadPack* pack, ThreadConfig* config, long packIndex){
    // build output on stack strings, move to heap only when handing off to writers
    string outstr, failedOut;
    // F22: from the input record bytes the reader counted (outputs are at most that unless reads grow)
    outstr.reserve(pack->bytes ? pack->bytes + 64 : pack->count * 320);
    int tid = config->getThreadId();
    // F14: per-pack (h0, h1) of every original read, in pack order; ownership passes to storePack()
    uint32* detHash = mDetDup ? new uint32[2 * (size_t)pack->count + 1] : NULL;

    int readPassed = 0;
    // F22: raw-text pack under the raw option set; a Read whose quality and sequence lengths differ (not produced
    // by the reader's fast path) keeps the general loop, for which the raw records become Read objects
    bool rawFast = mRawFast && pack->recs;
    if (rawFast) {
        for (int i = 0; i < pack->count; i++) {
            if (pack->recs[4 * (size_t)i + 1] != UINT32_MAX) continue;
            const Read* r = pack->data[i];
            if (!r || r->mQuality->size() != r->mSeq->size() || r->mSeq->size() > (size_t)INT32_MAX) { rawFast = false; break; }
        }
    }
    (rawFast ? mF22RawPacks : mF22GeneralPacks).fetch_add(1, std::memory_order_relaxed);
    if (rawFast)
        processRawLoop(pack, config, tid, outstr, detHash, readPassed);
    else if (pack->recs)
        materializePack(pack);
    if (!rawFast) {
    // F20: per-thread corrections of the delta statistics (NULL: post-filter statistics counted directly)
    Stats* const corr = mDeltaStats ? mCorr1[tid] : NULL;
    Stats* const pre = config->getPreStats1();
    static thread_local std::string snapS, snapQ;
    std::string& sS = snapS;   // one thread-local lookup per pack
    std::string& sQ = snapQ;
    for(int p=0;p<pack->count;p++){

        // original read1
        Read* or1 = pack->data[p];

        // stats the original read before trimming
        pre->statRead(or1);
        // F20: snapshot of the bases and qualities the pre-filter statistics just counted (later steps may
        // shorten or change this Read in place): the T2 batch row they were copied to, or else a copy. A Read
        // whose quality and sequence lengths differ keeps the unchanged post-filter statRead.
        const int L0 = or1->length();
        const bool delta = corr && or1->mQuality->size() == (size_t)L0;
        const char* s0 = NULL;
        const char* q0 = NULL;
        if (delta) {
            s0 = pre->lastSeq(); q0 = pre->lastQual();
            if (!s0) { sS.assign(*or1->mSeq); sQ.assign(*or1->mQuality); s0 = sS.data(); q0 = sQ.data(); }
        }

        // handling the duplication profiling
        bool dedupOut = false;
        if(mDetDup) {
            // same read, same point as checkRead(); deterministic mode is never used with --dedup
            mDuplicate->hashReadFast(or1, &detHash[p], &detHash[pack->count + p]);
        } else if(mDuplicate) {
            bool isDup = mDuplicate->checkRead(or1);
            if(mOptions->duplicate.dedup && isDup)
                dedupOut = true;
        }

        // filter by index
        if(mOptions->indexFilter.enabled && mFilter->filterByIndex(or1)) {
            // F20: no post-filter record: subtract the read in full
            if (delta) corr->statReadRaw(s0, q0, L0);
            recycleToPool(tid, or1);
            continue;
        }

        // fix MGI
        if(mOptions->fixMGI) {
            or1->fixMGI();
        }

        // umi processing
        if(mOptions->umi.enabled)
            mUmiProcessor->process(or1);

        int frontTrimmed = 0;
        // trim in head and tail, and apply quality cut in sliding window
        Read* r1 = mFilter->trimAndCut(or1, mOptions->trim.front1, mOptions->trim.tail1, frontTrimmed);

        if(r1 != NULL) {
            if(mOptions->polyGTrim.enabled)
                PolyX::trimPolyG(r1, config->getFilterResult(), mOptions->polyGTrim.minLen);
        }

        bool isAdapterDimer = false;
        if(r1 != NULL && mOptions->adapter.enabled){
            bool trimmed = false;
            if(mOptions->adapter.hasSeqR1)
                trimmed = AdapterTrimmer::trimBySequence(r1, config->getFilterResult(), mOptions->adapter.sequence, false);
            if(mOptions->adapter.hasFasta) {
                trimmed |= AdapterTrimmer::trimByMultiSequences(r1, config->getFilterResult(), mOptions->adapter.seqsInFasta, false);
            }

            if(trimmed )
                config->getFilterResult()->incTrimmedAdapterRead(1);

            // Check for adapter dimer: read shorter than threshold after adapter trimming
            // AND adapter was detected (requires evidence)
            if(r1 != NULL && trimmed && r1->length() <= mOptions->adapter.dimerMaxLen) {
                isAdapterDimer = true;
            }
        }

        if(r1 != NULL) {
            if(mOptions->polyXTrim.enabled)
                PolyX::trimPolyX(r1, config->getFilterResult(), mOptions->polyXTrim.minLen);
        }

        if(r1 != NULL) {
            if( mOptions->trim.maxLen1 > 0 && mOptions->trim.maxLen1 < r1->length())
                r1->resize(mOptions->trim.maxLen1);
        }

        int result = mFilter->passFilter(r1);

        if(isAdapterDimer)
            result = FAIL_ADAPTER_DIMER;

        config->addFilterResult(result, 1);

        bool posted = false;   // F20: the read has a post-filter record
        if(!dedupOut) {
            if( r1 != NULL &&  result == PASS_FILTER) {
                r1->appendToString(&outstr);

                // stats the read after filtering
                if (delta) {
                    // F20: a final read that is a prefix of the original only loses its tail; any other final
                    // read is counted by statRead after the original is subtracted in full
                    const int len = r1->length();
                    if (len <= L0 && r1->mQuality->size() == (size_t)len
                        && memcmp(r1->mSeq->data(), s0, len) == 0
                        && memcmp(r1->mQuality->data(), q0, len) == 0) {
                        if (len < L0)
                            corr->statRaw(s0, q0, L0, len, false);
                    } else {
                        corr->statReadRaw(s0, q0, L0);
                        config->getPostStats1()->statRead(r1);
                    }
                } else {
                    config->getPostStats1()->statRead(r1);
                }
                posted = true;
                readPassed++;
            } else if(mFailedWriter) {
                or1->appendToStringWithTag(&failedOut, FAILED_TYPES[result]);
            }
        }
        // F20: no post-filter record (filtered, or removed by --dedup): subtract the read in full (statReadRaw adds
        // exactly what statRaw(s, q, L, 0, true) adds; overrepresentation analysis is off under delta statistics)
        if (delta && !posted)
            corr->statReadRaw(s0, q0, L0);

        recycleToPool(tid, or1);
        // if no trimming applied, r1 should be identical to or1
        if(r1 != or1 && r1 != NULL)
            recycleToPool(tid, r1);
    }
    }   // F22: general loop

    if(mOptions->split.enabled) {
        // split output by each worker thread
        if(!mOptions->out1.empty())
            config->getWriter1()->writeString(outstr);
    }

    if(mLeftWriter) {
        mLeftWriter->input(tid, new string(std::move(outstr)));
    }
    if(mFailedWriter) {
        mFailedWriter->input(tid, new string(std::move(failedOut)));
    }

    if(mOptions->split.byFileLines)
        config->markProcessed(readPassed);
    else
        config->markProcessed(pack->count);

    // stack strings auto-cleanup - no manual delete needed

    if (mDetDup)
        mDuplicate->storePack(packIndex, detHash, pack->count);

    if (pack->recs) { giveRaw(pack->raw, pack->rawCap); delete[] pack->recs; }
    delete pack->data;
    delete pack;

    mPackProcessedCounter.fetch_add(1, std::memory_order_release);
    mBackpressureCV.notify_all();

    return true;
}

void SingleEndProcessor::readerTask()
{
    if(mOptions->verbose)
        loginfo("start to load data");
    long lastReported = 0;
    int slept = 0;
    long readNum = 0;
    bool splitSizeReEvaluated = false;
    Read** data = new Read*[PACK_SIZE];
    memset(data, 0, sizeof(Read*)*PACK_SIZE);
    int cpus = std::thread::hardware_concurrency();
    int bgzfBudget = std::max(1, ((int)cpus - mOptions->thread - 3) / 1);  // -workers -reader -writer
    FastqReader reader(mOptions->in1, true, mOptions->phred64, bgzfBudget);
    reader.setReadPool(mReadPool);
    int count=0;
    bool needToBreak = false;
    // F22: raw-text records (as the paired-end P1 reader): scanFast() takes a whole record under exactly the
    // conditions of read()'s whole-record fast path; any other record is read() as before
    size_t packBytes = 0;
    char* p1Raw = NULL; size_t p1Len = 0, p1Cap = 0; uint32_t* p1Recs = NULL;
    while(true){
        Read* read = NULL;
        bool p1Fast = false;
        if (mRawFast && !needToBreak) {
            if (!p1Recs) { takeRaw(p1Raw, p1Cap); p1Len = 0; p1Recs = new uint32_t[4 * (size_t)PACK_SIZE]; }
            p1Fast = reader.scanFast(p1Raw, p1Len, p1Cap, p1Recs + 4 * (size_t)count);
        }
        if (!p1Fast)
            read = reader.read();
        if((!read && !p1Fast) || needToBreak){
            // the last pack
            ReadPack* pack = new ReadPack;
            pack->data = data;
            pack->count = count;
            pack->bytes = packBytes;
            pack->raw = p1Raw; pack->rawCap = p1Cap; pack->recs = p1Recs; p1Raw = NULL; p1Cap = 0; p1Recs = NULL;
            mInputLists[mPackReadCounter % mOptions->thread]->produce(pack);
            mPackReadCounter++;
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
            if (p1Recs) p1Recs[4 * (size_t)count + 1] = UINT32_MAX;   // no raw text for this record
            if (mRawFast)
                packBytes += read->mName->size() + read->mSeq->size() + read->mStrand->size() + read->mQuality->size() + 4;
        }
        count++;
        // configured to process only first N reads
        if(mOptions->readsToProcess >0 && count + readNum >= mOptions->readsToProcess) {
            needToBreak = true;
        }
        if(mOptions->verbose && count + readNum >= lastReported + 1000000) {
            lastReported = count + readNum;
            string msg = "loaded " + to_string((lastReported/1000000)) + "M reads";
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
            mInputLists[mPackReadCounter % mOptions->thread]->produce(pack);
            mPackReadCounter++;
            mBackpressureCV.notify_all();
            //re-initialize data for next pack
            data = new Read*[PACK_SIZE];
            memset(data, 0, sizeof(Read*)*PACK_SIZE);
            // if the processor is far behind this reader, sleep and wait to limit memory usage
            {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                while( mPackReadCounter - mPackProcessedCounter.load(std::memory_order_acquire) > PACK_IN_MEM_LIMIT){
                    slept++;
                    mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
                }
            }
            readNum += count;
            // if the writer threads are far behind this reader, sleep and wait
            // check this only when necessary
            if(readNum % (PACK_SIZE * PACK_IN_MEM_LIMIT) == 0 && mLeftWriter) {
                std::unique_lock<std::mutex> lk(mBackpressureMtx);
                while(mLeftWriter->bufferLength() > PACK_IN_MEM_LIMIT) {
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

    for(int t=0; t<mOptions->thread; t++)
        mInputLists[t]->setProducerFinished();

    //std::unique_lock<std::mutex> lock(mRepo.readCounterMtx);
    mReaderFinished.store(true, std::memory_order_release);
    if(mOptions->verbose) {
        loginfo("Loading completed with " + to_string(mPackReadCounter) + " packs");
    }
    //lock.unlock();

    // if the last data initialized is not used, free it
    if(data != NULL)
        delete[] data;
}

void SingleEndProcessor::processorTask(ThreadConfig* config)
{
    SingleProducerSingleConsumerList<ReadPack*>* input = config->getLeftInput();
    // F14: the reader deals pack k to worker k % W and each worker consumes its list in order
    const long tid = config->getThreadId();
    long consumed = 0;
    while(true) {
        if(config->canBeStopped()){
            break;
        }
        while(input->canBeConsumed()) {
            ReadPack* data = input->consume();
            processSingleEnd(data, config, tid + (long)mOptions->thread * consumed++);
        }
        if(input->isProducerFinished()) {
            if(!input->canBeConsumed()) {
                if(mOptions->verbose) {
                    string msg = "thread " + to_string(config->getThreadId() + 1) + " data processing completed";
                    loginfo(msg);
                }
                break;
            }
        } else {
            std::unique_lock<std::mutex> lk(mBackpressureMtx);
            mBackpressureCV.wait_for(lk, std::chrono::milliseconds(1));
        }
    }
    input->setConsumerFinished();

    // F14: every worker takes one shard of the input-order replay (barriers inside), as in paired-end
    if (mDetDup)
        mDuplicate->endPhase((int)tid, mOptions->thread);

    if(mFinishedThreads.fetch_add(1, std::memory_order_release) + 1 == mOptions->thread) {
        if(mLeftWriter)
            mLeftWriter->setInputCompleted();
        if(mFailedWriter)
            mFailedWriter->setInputCompleted();
    }

    if(mOptions->verbose) {
        string msg = "thread " + to_string(config->getThreadId() + 1) + " finished";
        loginfo(msg);
    }
}

void SingleEndProcessor::writerTask(WriterThread* config)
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
