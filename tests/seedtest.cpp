// F17d exactness test: ev1MatchAllSeeded (seeded) vs ev1MatchAdapter (stock's per-position scan, from EV1) for all 234
// known adapters on random reads. Build: c++ -std=c++11 -O2 -I src seedtest.cpp -o seedtest
#include <string>
#include <map>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <random>
using namespace std;
#include "knownadapters.h"
#include "seedtest.inc"   // generated from src/evaluator.cpp by tests/run_unit.sh
int main(int argc, char** argv) {
    long N = argc > 1 ? atol(argv[1]) : 200000;
    map<string, string> kn = getKnownAdapter();
    vector<const string*> ad; for (auto& kv : kn) ad.push_back(&kv.first);
    const int NA = (int)ad.size();
    AdapterSeedIndex ix; ix.build(ad);
    mt19937_64 g(20261130);
    const char* AL = "ACGTNacgt";
    vector<char> active(NA, 1); vector<uint64_t> cand; vector<short> o1(NA), o2(NA);
    long bad = 0, hits = 0, cmp = 0;
    for (long t = 0; t < N; t++) {
        int rlen = 1 + (int)(g() % 400);
        string r(rlen, 'A');
        int K = (g() % 3 == 0) ? 9 : 4;                          // sometimes N and lowercase bytes
        for (auto& c : r) c = AL[g() % K];
        int nins = (int)(g() % 3);                               // embed 0-2 mutated adapter fragments
        for (int e = 0; e < nins; e++) {
            const string& a = *ad[g() % NA]; int at = (int)(g() % rlen); int len = (int)(g() % (a.size() + 1));
            for (int k = 0; k < len && at + k < rlen; k++) {
                char c = a[k];
                if (g() % 20 == 0) c = AL[g() % K];               // ~5% substitutions (around the 1/16 allowance)
                r[at + k] = c;
            }
        }
        if (g() % 4 == 0) for (int a = 0; a < NA; a++) active[a] = (g() % 3) != 0; else fill(active.begin(), active.end(), 1);
        fill(o1.begin(), o1.end(), -1); fill(o2.begin(), o2.end(), -1);
        for (int a = 0; a < NA; a++) {
            if (!active[a]) continue;
            int alen = (int)ad[a]->size(); if (alen >= rlen) continue;
            o1[a] = (short)ev1MatchAdapter(r.c_str(), rlen, ad[a]->c_str(), alen);
        }
        ev1MatchAllSeeded(ix, ad, active, r.c_str(), rlen, o2.data(), cand);
        for (int a = 0; a < NA; a++) { cmp++; hits += o1[a] >= 0; if (o1[a] != o2[a]) { if (bad++ < 5) printf("MISMATCH rlen %d adapter %d: stock %d seeded %d\n", rlen, a, o1[a], o2[a]); } }
    }
    printf("reads %ld  adapter-read pairs %ld  matches %ld  mismatches %ld\n", N, cmp, hits, bad);
    return bad ? 1 : 0;
}
