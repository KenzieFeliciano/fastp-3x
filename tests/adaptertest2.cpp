// F21 exactness test: the whole match decision of trimBySequence (found, pos, insertion/deletion phase) of
// stock fastp v1.3.7 (its three loops, copied verbatim below, with stock's Matcher and countMismatchesBounded)
// versus the candidate (firstHammingMatch + FASTP_FOGM, extracted verbatim from src/adaptertrimmer.cpp, and the
// F22 adapterMatchPos that trimBySequence and trimBySequenceRaw call), plus
// firstOneGapMatchV versus firstOneGapMatch on every call. Inputs place mutated adapter copies anywhere in the read
// (also running off its end, and A-tailed adapter dimers at its start), over 2-, 4- and 5-letter alphabets,
// adapter lengths 1-140 (the vector one-gap path covers <= 112) and reads up to 1100 bases (the vector hamming
// path covers <= 1024). Build and run: tests/run_unit.sh
#include "matcher.h"
#include "simd.h"
#include <algorithm>
#include <climits>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>
using std::min; using std::max;
#include FOGM2

struct Dec { bool found; int pos; int phase; };

static Dec stockDecision(const char* rdata, int rlen, const char* adata, int alen, int matchReq) {
    const int allowOneMismatchForEach = 8;
    Dec d = {false, 0, 0};
    if(alen < matchReq) return d;
    int pos=0; bool found = false; int start = 0;
    if(alen >= 16) start = -4; else if(alen >= 12) start = -3; else if(alen >= 8) start = -2;
    for(pos = start; pos<rlen-matchReq; pos++) {
        int cmplen = min(rlen - pos, alen);
        int allowedMismatch = cmplen/allowOneMismatchForEach;
        int startOffset = max(0, -pos);
        int mismatch = fastp_simd::countMismatchesBounded(adata + startOffset, rdata + startOffset + pos, cmplen - startOffset, allowedMismatch);
        if(mismatch <= allowedMismatch) { found = true; break; }
    }
    int phase = found ? 1 : 0;
    if(!found) {
        for(pos = 0; pos<rlen-matchReq-1; pos++) {
            int cmplen = min(rlen - pos - 1, alen);
            int allowedMismatch = cmplen/allowOneMismatchForEach -1;
            if(Matcher::matchWithOneInsertion(rdata, adata, cmplen, allowedMismatch)) { found = true; phase = 2; break; }
        }
    }
    if(!found) {
        for(pos = 0; pos<rlen-matchReq; pos++) {
            int cmplen = min(rlen - pos, alen - 1);
            int allowedMismatch = cmplen/allowOneMismatchForEach -1;
            if(Matcher::matchWithOneInsertion(adata, rdata, cmplen, allowedMismatch)) { found = true; phase = 3; break; }
        }
    }
    d.found = found; d.pos = found ? pos : 0; d.phase = phase;
    return d;
}

static long gapCalls = 0, gapBad = 0;
static int checkedFogm(const char* ins, const char* nor, int cBase, int cCap, int posEnd) {
    const int v = FASTP_FOGM(ins, nor, cBase, cCap, posEnd);
    const int s = firstOneGapMatch(ins, nor, cBase, cCap, posEnd);
    gapCalls++;
    if (v != s && gapBad++ < 5) printf("FOGM MISMATCH cBase %d cCap %d posEnd %d: %d vs %d\n", cBase, cCap, posEnd, v, s);
    return v;
}

static Dec candDecision(const char* rdata, int rlen, const char* adata, int alen, int matchReq) {
    Dec d = {false, 0, 0};
    if(alen < matchReq) return d;
    int start = 0;
    if(alen >= 16) start = -4; else if(alen >= 12) start = -3; else if(alen >= 8) start = -2;
    const int p0 = firstHammingMatch(rdata, rlen, adata, alen, start, rlen - matchReq);
    if (p0 != INT_MIN) { d.found = true; d.pos = p0; d.phase = 1; return d; }
    const int p1 = checkedFogm(rdata, adata, rlen - 1, alen, rlen - matchReq - 1);
    if (p1 >= 0) { d.found = true; d.pos = p1; d.phase = 2; return d; }
    const int p2 = checkedFogm(adata, rdata, rlen, alen - 1, rlen - matchReq);
    if (p2 >= 0) { d.found = true; d.pos = p2; d.phase = 3; return d; }
    return d;
}

int main(int argc, char** argv) {
    long N = argc > 1 ? atol(argv[1]) : 2000000;
    std::mt19937_64 g(20261201);
    const char* AL = "ACGTN";
    long bad = 0, tested = 0, ph[4] = {0, 0, 0, 0};
    for (long t = 0; t < N; t++) {
        const int big = (int)(g() % 50) == 0;
        int alen = 1 + (int)(g() % 140), rlen = big ? (int)(g() % 1100) : (int)(g() % 260), matchReq = 1 + (int)(g() % 10);
        if ((int)(g() % 3) == 0) matchReq = 4;
        int sig = (int)(g() % 4);
        int K = sig == 0 ? 2 : sig == 1 ? 4 : 5;
        std::string a(alen, 'A'), r(rlen, 'A');
        for (auto& ch : a) ch = AL[g() % K];
        for (int k = 0; k < rlen; k++) r[k] = AL[g() % K];
        int mode = (int)(g() % 4);   // 0: random; 1: adapter copy at a random offset; 2: at the start, A-tailed; 3: near the end
        if (mode && rlen) {
            std::string m = a; int edits = (int)(g() % 7);
            for (int e = 0; e < edits && !m.empty(); e++) { int k = (int)(g() % m.size()); int op = (int)(g() % 3);
                if (op == 0) m[k] = AL[g() % K]; else if (op == 1) m.insert(m.begin() + k, AL[g() % K]); else m.erase(m.begin() + k); }
            int off = mode == 1 ? (int)(g() % rlen) : mode == 2 ? 0 : max(0, rlen - (int)(g() % 40));
            int skip = mode == 2 ? (int)(g() % 5) : 0;
            for (int k = 0; off + k < rlen && skip + k < (int)m.size(); k++) r[off + k] = m[skip + k];
        }
        const char* rd = r.c_str(); const char* ad = a.c_str();
        Dec s = stockDecision(rd, rlen, ad, alen, matchReq), c = candDecision(rd, rlen, ad, alen, matchReq);
        int mp = 0;   // F22: the factored decision used by trimBySequence and trimBySequenceRaw
        const bool mf = adapterMatchPos(rd, rlen, ad, alen, matchReq, mp);
        if (mf != s.found || (mf && mp != s.pos)) c.found = !s.found;   // counted as a mismatch below
        tested++; ph[s.phase]++;
        if (s.found != c.found || s.pos != c.pos || s.phase != c.phase) {
            if (bad++ < 5) printf("MISMATCH rlen %d alen %d req %d: stock %d/%d/%d cand %d/%d/%d\n", rlen, alen, matchReq,
                                  s.found, s.pos, s.phase, c.found, c.pos, c.phase);
        }
    }
    printf("tested %ld  phases none/hamming/insertion/deletion %ld/%ld/%ld/%ld  decision mismatches %ld  "
           "one-gap calls %ld mismatches %ld\n", tested, ph[0], ph[1], ph[2], ph[3], bad, gapCalls, gapBad);
    return (bad || gapBad) ? 1 : 0;
}
