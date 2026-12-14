// F17c exactness test: stock's one-gap loops (calling stock Matcher::matchWithOneInsertion from src/matcher.cpp)
// versus firstOneGapMatch (extracted verbatim from src/adaptertrimmer.cpp). Build:
// sed -n '/^static int firstOneGapMatch/,/^}/p' src/adaptertrimmer.cpp > fogm.inc && c++ -std=c++11 -O2 -I src -include climits -include vector -include algorithm adaptertest.cpp src/matcher.cpp -o adaptertest
#include "matcher.h"
#include <cstdio>
#include <random>
#include <string>
using std::min;
#include FOGM
static int stockIns(const char* r, const char* a, int rlen, int alen, int matchReq) {
    for (int pos = 0; pos < rlen - matchReq - 1; pos++) {
        int c = min(rlen - pos - 1, alen);
        if (Matcher::matchWithOneInsertion(r, a, c, c / 8 - 1)) return pos;
    }
    return -1;
}
static int stockDel(const char* r, const char* a, int rlen, int alen, int matchReq) {
    for (int pos = 0; pos < rlen - matchReq; pos++) {
        int c = min(rlen - pos, alen - 1);
        if (c < 1) continue;   // alen == 1: stock would index accMismatchFromRight[-1] (undefined); nothing can match
        if (Matcher::matchWithOneInsertion(a, r, c, c / 8 - 1)) return pos;
    }
    return -1;
}
int main(int argc, char** argv) {
    long N = argc > 1 ? atol(argv[1]) : 2000000;
    std::mt19937_64 g(20261130);
    const char* AL = "ACGTN";
    long bad = 0, insHits = 0, delHits = 0, tested = 0;
    for (long t = 0; t < N; t++) {
        int alen = 1 + (int)(g() % 70), rlen = (int)(g() % 260), matchReq = 1 + (int)(g() % 10);
        if (alen < matchReq) continue;                       // trimBySequence returns before the loops
        int sig = (int)(g() % 4);                            // alphabet: 2, 4 or 5 symbols (small alphabets: many matches)
        int K = sig == 0 ? 2 : sig == 1 ? 4 : 5;
        std::string a(alen, 'A'), r(rlen + 1, 'A');
        for (auto& ch : a) ch = AL[g() % K];
        for (int k = 0; k < rlen; k++) r[k] = AL[g() % K];
        int mode = (int)(g() % 3);                           // 1: read starts with a mutated adapter copy (near-threshold)
        if (mode && rlen) {
            std::string m = a; int edits = (int)(g() % 6);
            for (int e = 0; e < edits && !m.empty(); e++) { int k = (int)(g() % m.size()); int op = (int)(g() % 3);
                if (op == 0) m[k] = AL[g() % K]; else if (op == 1) m.insert(m.begin() + k, AL[g() % K]); else m.erase(m.begin() + k); }
            for (int k = 0; k < rlen && k < (int)m.size(); k++) r[k] = m[k];
        }
        r[rlen] = 0; r.resize(rlen);                         // c_str terminator as in fastp
        const char* rd = r.c_str(); const char* ad = a.c_str();
        int s1 = stockIns(rd, ad, rlen, alen, matchReq), n1 = firstOneGapMatch(rd, ad, rlen - 1, alen, rlen - matchReq - 1);
        int s2 = stockDel(rd, ad, rlen, alen, matchReq), n2 = firstOneGapMatch(ad, rd, rlen, alen - 1, rlen - matchReq);
        tested++; insHits += s1 >= 0; delHits += s2 >= 0;
        if (s1 != n1 || s2 != n2) { if (bad++ < 5) printf("MISMATCH rlen %d alen %d req %d ins %d/%d del %d/%d\n", rlen, alen, matchReq, s1, n1, s2, n2); }
    }
    printf("tested %ld  insertion matches %ld  deletion matches %ld  mismatches %ld\n", tested, insHits, delHits, bad);
    return bad ? 1 : 0;
}
