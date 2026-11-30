#ifndef FILTER_RESULT_H
#define FILTER_RESULT_H

#include <iostream>
#include <stdio.h>
#include <stdlib.h>
#include <string>
#include <vector>
#include "common.h"
#include "options.h"
#include <fstream>
#include <map>
#include <vector>
#include <string>

struct classcomp {
    bool operator() (const string& lhs, const string& rhs) const {
        if (lhs.length() < rhs.length())
            return true;
        else if(lhs.length() == rhs.length()) {
            return lhs < rhs;
        } else
            return false;
    }
};

using namespace std;

// candidate: adapter-map updates deferred while g_adapterLog is set (dynamic scheduling); replayed in
// baseline per-thread order. kind 1 = single R1, 2 = single R2, 3 = paired (a1, a2).
struct AdapterEvent { int kind; std::string a; std::string b; };
extern thread_local std::vector<AdapterEvent>* g_adapterLog;

class FilterResult{
public:
    FilterResult(Options* opt, bool paired = false);
    ~FilterResult();
    inline long* getFilterReadStats() {return mFilterReadStats;}
    void addFilterResult(int result, int readNum=1);
    static FilterResult* merge(vector<FilterResult*>& list);
    void print();
    // for single end
    void addAdapterTrimmed(string adapter, bool isR2 = false);
    // for paired end
    void addAdapterTrimmed(string adapter1, string adapter2);
    void replayAdapterEvent(const AdapterEvent& ev);
    void applySingleAdapter(string& adapter, bool isR2);
    void applyPairedAdapters(string& adapter1, string& adapter2);
    void incTrimmedAdapterRead(int count = 1);
    void addPolyXTrimmed(int base, int length);
    long getTotalPolyXTrimmedReads();
    long getTotalPolyXTrimmedBases();
    // a part of JSON report
    void reportJson(ofstream& ofs, string padding);
    // a part of JSON report for adapters
    void reportAdapterJson(ofstream& ofs, string padding);
    // a part of JSON report for polyX trim
    void reportPolyXTrimJson(ofstream& ofs, string padding);
    // a part of HTML report
    void reportHtml(ofstream& ofs, long totalReads, long totalBases);
    // a part of HTML report for adapters
    void reportAdapterHtml(ofstream& ofs, long totalBases);
    void outputAdaptersJson(ofstream& ofs, map<string, long, classcomp>& adapterCounts);
    int outputAdaptersHtml(ofstream& ofs, map<string, long, classcomp>& adapterCounts, long totalBases, int limitCount = 0);
    int getAdapterReportCount(map<string, long, classcomp>& adapterCounts);
    // deal with base correction results
    long* getCorrectionMatrix() {return mCorrectionMatrix;}
    long getTotalCorrectedBases();
    void addCorrection(char from, char to);
    long getCorrectionNum(char from, char to);
    void incCorrectedReads(int count);
    void addMergedPairs(int pairs);
    bool isLowComplexity(string& adapter);


public:
    Options* mOptions;
    bool mPaired;
    long mCorrectedReads;
    long mMergedPairs;
private:
    long mFilterReadStats[FILTER_RESULT_TYPES];
    long mTrimmedAdapterRead;
    long mTrimmedAdapterBases;
    long mTrimmedPolyXReads[4] = {0};
    long mTrimmedPolyXBases[4] = {0};
    map<string, long, classcomp> mAdapter1;
    map<string, long, classcomp> mAdapter2;
    long* mCorrectionMatrix;
    // F12: set on a merged result whose adapter maps hold only the keys that can reach the 1% report threshold;
    // the totals the reports need (sum of counts, sum of length * count) are then taken from here.
    bool mAdSummary = false;
    long mAdTotal1 = 0, mAdBases1 = 0, mAdTotal2 = 0, mAdBases2 = 0;
    void adapterTotals(map<string, long, classcomp>& m, long& total, long& bases);
};

#endif