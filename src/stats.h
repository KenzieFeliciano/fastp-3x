#ifndef STATS_H
#define STATS_H

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include <map>
#include "read.h"
#include "options.h"

using namespace std;

class Stats{
public:
    // this @guessedCycles parameter should be calculated using the first several records
    Stats(Options* opt, bool isRead2 = false, int guessedCycles = 0, int bufferMargin = 1024);
    ~Stats();
    int getCycles();
    long getReads();
    long getBases();
    long getQ20();
    long getQ30();
    long getQ40();
    long getGCNumber();
    long* getQualHist();
    // by default the qualified qual score is Q20 ('5')
    void statRead(Read* r);
    void statReadRaw(const char* seq, const char* qual, int len);
    // F20: the bases and qualities of the read most recently counted by statRead/statReadRaw when it took the T2
    // path: the batch row it was copied to, which nothing changes until the next statRead/statReadRaw on this
    // object (t2Flush only writes padding behind each row's last 16-byte vector). NULL when it took the E1 loop.
    const char* lastSeq() const { return mLastSeq; }
    const char* lastQual() const { return mLastQual; }
    void statReadImpl(const char* seqstr, const char* qualstr, int len, Read* r);

    static Stats* merge(vector<Stats*>& list);
    void print();
    void summarize(bool forced = false);
    // a port of JSON report
    void reportJson(ofstream& ofs, string padding);
    // a port of HTML report
    void reportHtml(ofstream& ofs, string filteringType, string readName);
    void reportHtmlQuality(ofstream& ofs, string filteringType, string readName);
    void reportHtmlContents(ofstream& ofs, string filteringType, string readName);
    void reportHtmlKMER(ofstream& ofs, string filteringType, string readName);
    void reportHtmlORA(ofstream& ofs, string filteringType, string readName);
    bool isLongRead();
    void initOverRepSeq();
    int getMeanLength();

public:
    static string list2string(double* list, int size);
    static string list2string(double* list, int size, long* coords);
    static string list2string(long* list, int size);
    static int base2val(char base);
    // candidate (exact delta post-filter statistics): count positions [from, len) of a raw read;
    // countRead adds one read. combineDelta builds pre + extra - corr exactly like merge() would.
    void statRaw(const char* seq, const char* qual, int len, int from, bool countRead);
    static Stats* combineDelta(Stats* pre, Stats* extra, Stats* corr);
    // sums children over their FULL buffers (corrections are not contiguous from cycle 0)
    static Stats* mergeFullBuffer(vector<Stats*>& list);

private:
    static const int CYCLE_ARRAY_COUNT = 18; // 8 content + 8 quality + 2 derived totals
    void setCyclePointers(int bufLen);
    void extendBuffer(int newBufLen);
    string makeKmerTD(int i, int j);
    string kmer3(int val);
    string kmer2(int val);
    void deleteOverRepSeqDist();
    bool overRepPassed(string& seq, long count);

private:
    Options* mOptions;
    bool mIsRead2;
    long mReads;
    int mEvaluatedSeqLen;
    /* 
    why we use 8 here?
    map A/T/C/G/N to 0~7 by their ASCII % 8:
    'A' % 8 = 1
    'T' % 8 = 4
    'C' % 8 = 3
    'G' % 8 = 7
    'N' % 8 = 6
    */
    // Per-cycle totals are reconstructed before summary from the eight buckets.
    // Layout: [Content[0..7] | Qual[0..7] | TotalBase | TotalQual]
    // candidate: per-(base,cycle) staging cell, count << 40 | sum of (qual - 33 + 161); folded into
    // mCycleBaseContents / mCycleBaseQual by foldQualHist() (called before every reader). Declared
    // ahead of the cycle/histogram block so out-of-range quality bytes (undefined behaviour in the
    // baseline too; negative indices with signed char, >= 128 with unsigned) land on the same members
    // as in v17 and never on these fields.
    uint64_t* mCycleStage;
    long mStageReads;
    long *mCycleBuffer;
    long *mCycleBaseContents[8];
    long *mCycleBaseQual[8];
    long *mCycleTotalBase;
    long *mCycleTotalQual;
    long *mKmer;
    long mBaseQualHistogram[128];
    // candidate: 4-way split accumulators (by cycle & 3) break the store->load chain on
    // repeated quality bytes; folded exactly into mBaseQualHistogram before any read.
    long mQualHistSplit[4][128];
    void foldQualHist();

    map<string, double*> mQualityCurves;
    map<string, double*> mContentCurves;
    map<string, long> mOverRepSeq;
    map<string, long*> mOverRepSeqDist;


    int mCycles;
    int mBufLen;
    long mBases;
    // Preserve the original cumulative behavior of summarize(forced=true).
    long mQ20Summarized;
    long mQ30Summarized;
    long mBaseContents[8];
    long mQ20Total;
    long mQ30Total;
    long mQ40Total;
    bool summarized;
    long mKmerMax;
    long mKmerMin;
    int mKmerBufLen;
    long mLengthSum;

    // T2 (exact batched statistics, NEON builds only; see the T2 block in stats.cpp). Reads of at
    // most T2_MAXLEN bases are copied into a small row batch; per-cycle counts, quality sums, the
    // quality histogram and the 5-mer counts are produced from the batch with vector code and
    // added to the same arrays as before. foldQualHist() empties the batch, so every reader that
    // already folds sees exactly the E1 values.
    uint8_t* mT2Seq;        // rows of bases, mT2Stride apart
    uint8_t* mT2Qual;       // rows of quality bytes
    int* mT2Len;            // length of each row
    int* mT2Other;          // rows with a byte that is not A, T, C or G
    int mT2Others;          // how many
    int mT2Rows;            // rows in use
    int mT2RowCap;          // rows allocated (<= 254: per-cycle counts are 8-bit per batch)
    int mT2Cap;             // bytes per row, a multiple of 16
    int mT2Stride;          // mT2Cap + 16
    int mT2MaxLen;          // longest row in the batch
    int mT2MinLen;          // shortest row in the batch
    long mT2Bases;          // bases in the batch
    long mT2TailPad;        // padding bytes inside the rows' last 16-byte vectors
    uint32_t* mT2K6;        // staged 6-mer / single 5-mer counts, folded into mKmer
    uint64_t mT2K6Pending;  // increments since the last fold
    uint8_t mT2QVals[8];    // quality bytes of the vector histogram path
    int mT2QN;              // how many of them are valid (0: not this path)
    bool mT2QWin;           // window histogram path in use
    uint8_t mT2QLo;         // lowest byte of the window
    uint8_t mT2QSeen[256];  // quality bytes met so far by the byte-by-byte path
    uint32_t* mT2Q2;        // four tables of staged pair cells (4096) and per-byte cells (256), folded into mBaseQualHistogram
    uint64_t mT2Q2Pending;  // upper bound of the increments since the last fold
    const char* mLastSeq;   // F20: see lastSeq()
    const char* mLastQual;
    void t2Alloc(int cap);
    void t2Insert(const char* seq, const char* qual, int len);
    void t2Flush();
    void t2FoldKmer();
    void t2FoldQual();
};

#endif
