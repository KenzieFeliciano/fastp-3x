#include "adaptertrimmer.h"
#include "matcher.h"
#include "simd.h"
#include <climits>
#include <vector>

// F17c: exact replacement for stock's one-gap search loops in trimBySequence.
// Stock calls Matcher::matchWithOneInsertion(ins, nor, c, c/8 - 1) for pos = 0, 1, ... with c(pos) = min(cBase - pos,
// cCap). The pointers are NOT offset by pos (stock behaviour, kept), so each call depends on c only.
// matchWithOneInsertion(ins, nor, c, d) == exists i in [1, c-1] with L(i-1) + R(i) <= d, where
//   L(i-1) = #{k < i : ins[k] != nor[k]} = P(i)                 (prefix, aligned)
//   R(i)   = #{i <= k < c : ins[k+1] != nor[k]} = S(c) - S(i)   (suffix, shifted by one; S(k) = #{j < k : ins[j+1] != nor[j]})
// Its early exits never change that answer: the first loop stops once L(i) + R(c-1) > d, and the final loop returns
// false at the same index, before any later L is read; since R(i) >= R(c-1) no later i could pass. The second loop's
// stop sets R(p) = d+1 for p < i only where the true L(p-1) + R(p) >= L(0) + R(i) > d already. Hence the result is
//   S(c) + min_{1<=i<=c-1} (P(i) - S(i)) <= d,
// computed here for every c with one O(cmax) pass instead of one O(c) call per pos. Returns stock's pos, or -1.
// Verified against stock's code by unit-negctl-free brute force (../adaptertest.cpp).
static int firstOneGapMatch(const char* ins, const char* nor, int cBase, int cCap, int posEnd) {
    if (posEnd <= 0) return -1;
    const int cmax = std::min(cBase, cCap);          // c(0) is the largest c the loop can use
    if (cmax < 2) return -1;                         // c <= 1: no insertion point, stock returns false
    thread_local std::vector<int> S, M;
    if ((int)S.size() < cmax + 1) { S.resize(cmax + 1); M.resize(cmax + 1); }
    int P = 0;                                       // P(k) while building
    S[0] = 0;
    M[0] = M[1] = INT_MAX;
    int best = INT_MAX;                              // min_{1<=i<=k-1} (P(i) - S(i))
    for (int k = 1; k <= cmax; k++) {
        if (k >= 2) M[k] = best = std::min(best, P - S[k - 1]);   // adds i = k-1 (P == P(k-1) here)
        P += ins[k - 1] != nor[k - 1];
        S[k] = S[k - 1] + (ins[k] != nor[k - 1]);
    }
    for (int pos = 0; pos < posEnd; pos++) {
        const int c = std::min(cBase - pos, cCap);
        if (c >= 2 && S[c] + M[c] <= c / 8 - 1)
            return pos;
    }
    return -1;
}

AdapterTrimmer::AdapterTrimmer(){
}


AdapterTrimmer::~AdapterTrimmer(){
}

bool AdapterTrimmer::trimByOverlapAnalysis(Read* r1, Read* r2, FilterResult* fr, int diffLimit, int overlapRequire, double diffPercentLimit) {
    OverlapResult ov = OverlapAnalysis::analyze(r1, r2, diffLimit, overlapRequire, diffPercentLimit);
    return trimByOverlapAnalysis(r1, r2, fr, ov);
}

bool AdapterTrimmer::trimByOverlapAnalysis(Read* r1, Read* r2, FilterResult* fr, OverlapResult ov, int frontTrimmed1, int frontTrimmed2) {
    int ol = ov.overlap_len;
    if(ov.overlapped && ov.offset < 0) {

        //5'      ......frontTrimmed1......|------------------------------------------|----- 3'
        //3' -----|-------------------------------------------|......frontTrimmed2.....      5'

        int len1 = min(r1->length(), ol + frontTrimmed2);
        int len2 = min(r2->length(), ol + frontTrimmed1);
        string adapter1 = r1->mSeq->substr(len1, r1->length() - len1);
        string adapter2 = r2->mSeq->substr(len2, r2->length() - len2);

        if(_DEBUG) {
            cerr << adapter1 << endl;
            cerr << adapter2 << endl;
            cerr << "frontTrimmed2: " << frontTrimmed1 << endl;
            cerr << "frontTrimmed2: " << frontTrimmed2 << endl;
            cerr << "overlap:" << ov.offset << "," << ov.overlap_len << ", " << ov.diff << endl;
            r1->print();
            r2->reverseComplement()->print();
            cerr <<endl;
        }
        r1->resize(len1);
        r2->resize(len2);

        fr->addAdapterTrimmed(adapter1, adapter2);
        return true;
    }
    return false;
}

bool AdapterTrimmer::trimByMultiSequences(Read* r, FilterResult* fr, vector<string>& adapterList, bool isR2) {
    int matchReq = 4;
    if(adapterList.size() > 16)
        matchReq = 5;
    if(adapterList.size() > 256)
        matchReq = 6;
    bool trimmed = false;

    string* originalSeq = r->mSeq;
    for(int i=0; i<adapterList.size(); i++) {
        trimmed |= trimBySequence(r, fr, adapterList[i], isR2, matchReq);
    }

    return trimmed;
}

bool AdapterTrimmer::trimBySequence(Read* r, FilterResult* fr, string& adapterseq, bool isR2, int matchReq) {
    const int allowOneMismatchForEach = 8;

    int rlen = r->length();
    int alen = adapterseq.length();

    const char* adata = adapterseq.c_str();
    const char* rdata = r->mSeq->c_str();

    if(alen < matchReq)
        return false;

    int pos=0;
    bool found = false;
    int start = 0;
    if(alen >= 16)
        start = -4;
    else if(alen >= 12)
        start = -3;
    else if(alen >= 8)
        start = -2;
    // we start from negative numbers since the Illumina adapter dimer usually have the first A skipped as A-tailing
    // try exact match with hamming distance (no insertion of deletion)
    for(pos = start; pos<rlen-matchReq; pos++) {
        int cmplen = min(rlen - pos, alen);
        int allowedMismatch = cmplen/allowOneMismatchForEach;
        int startOffset = max(0, -pos);
        int mismatch = fastp_simd::countMismatchesBounded(
            adata + startOffset, rdata + startOffset + pos,
            cmplen - startOffset, allowedMismatch);
        bool matched = (mismatch <= allowedMismatch);
        if(matched) {
            found = true;
            break;
        }

    }

    // if failed to exact match, we try one gap
    // to lower computational cost, we only allow one gap, and it's much enough for short reads
    // we try insertion in the sequence
    bool hasInsertion = false;
    if(!found) {
        // F17c: same result and pos as stock's loop over Matcher::matchWithOneInsertion(rdata, adata,
        // min(rlen - pos - 1, alen), cmplen/8 - 1) for pos < rlen - matchReq - 1 (see firstOneGapMatch)
        static_assert(sizeof(int) >= 4, "");
        const int p = firstOneGapMatch(rdata, adata, rlen - 1, alen, rlen - matchReq - 1);
        if (p >= 0) {
            pos = p;
            found = true;
            hasInsertion = true;
        }
    }

    // if failed to exact match, and failed to match with one insertion in sequence
    // we then try deletion in the sequence
    bool hasDeletion = false;
    if(!found) {
        // F17c: same result and pos as stock's loop over Matcher::matchWithOneInsertion(adata, rdata,
        // min(rlen - pos, alen - 1), cmplen/8 - 1) for pos < rlen - matchReq
        const int p = firstOneGapMatch(adata, rdata, rlen, alen - 1, rlen - matchReq);
        if (p >= 0) {
            pos = p;
            found = true;
            hasDeletion = true;
        }
    }

    if(found) {
        if(pos < 0) {
            string adapter = adapterseq.substr(0, alen+pos);
            r->mSeq->resize(0);
            r->mQuality->resize(0);
            if(fr) {
                fr->addAdapterTrimmed(adapter, isR2);
            }

        } else {
            string adapter = r->mSeq->substr(pos, rlen-pos);
            r->resize(pos);
            if(fr) {
                fr->addAdapterTrimmed(adapter, isR2);
            }
        }
        return true;
    }

    return false;
}

bool AdapterTrimmer::test() {
    Read r("@name",
        "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGG",
        "+",
        "///EEEEEEEEEEEEEEEEEEEEEEEEEE////EEEEEEEEEEEEE////E////E");
    string adapter = "TTTTCCACGGGGATACTACTG";
    bool trimmed = AdapterTrimmer::trimBySequence(&r, NULL, adapter);
    if (*r.mSeq != "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAA")
        return false;

    Read read("@name",
        "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGGAAATTTCCCGGGAAATTTCCCGGGATCGATCGATCGATCGAATTCC",
        "+",
        "///EEEEEEEEEEEEEEEEEEEEEEEEEE////EEEEEEEEEEEEE////E////EEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE");
    vector<string> adapterList;
    adapterList.push_back("GCTAGCTAGCTAGCTA");
    adapterList.push_back("AAATTTCCCGGGAAATTTCCCGGG");
    adapterList.push_back("ATCGATCGATCGATCG");
    adapterList.push_back("AATTCCGGAATTCCGG");
    trimmed = AdapterTrimmer::trimByMultiSequences(&read, NULL, adapterList);
    if (*read.mSeq != "TTTTAACCCCCCCCCCCCCCCCCCCCCCCCCCCCAATTTTAAAATTTTCCCCGGGG") {
        cerr << read.mSeq << endl;
        return false;
    }

    return true;
}