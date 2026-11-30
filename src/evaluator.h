#ifndef EVALUATOR_H
#define EVALUATOR_H

#include <stdio.h>
#include <stdlib.h>
#include <string>
#include "options.h"
#include "util.h"
#include "read.h"
#include <vector>
#include <utility>

using namespace std;

class Evaluator{
public:
    Evaluator(Options* opt);
    ~Evaluator();
    // evaluate how many reads are stored in the input file
    void evaluateReadNum(long& readNum);
    string evalAdapterAndReadNum(long& readNum, bool isR2);
    bool isTwoColorSystem();
    void evaluateSeqLen();
    void evaluateOverRepSeqs();
    void computeOverRepSeq(string filename, map<string, long>& hotseqs, int seqLen);
    int computeSeqLen(string filename);

    static bool test();
    static string matchKnownAdapter(string seq);
private:
    Options* mOptions;
    string int2seq(unsigned int val, int seqlen);
    int seq2int(string* seq, int pos, int seqlen, int lastVal = -1);
    int seq2int(string& seq, int pos, int seqlen, int lastVal = -1);
    string getAdapterWithSeed(int seed, Read** loadedReads, long records, int keylen);
    string checkKnownAdapters(Read** reads, long num);
    // EV1 (F15): the unchanged serial versions, kept for FASTP_DISABLE_EV1=1 and the FASTP_EV1_CHECK=1 self-check
    string checkKnownAdaptersOrig(Read** reads, long num);
    // EV1: getAdapterWithSeed() on a precomputed list of the seed's (read, position) occurrences, in the order
    // the original forward and backward scans visit them
    string getAdapterWithSeedOcc(int seed, Read** loadedReads, const std::vector<std::pair<int, int> >& occ, int keylen);
    string finishSeedAdapter(int seed, int keylen, const string& forwardPath, const string& backwardPath, bool reachedLeaf);
};


#endif