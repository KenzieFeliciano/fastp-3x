#include "evaluator.h"
#include "fastqreader.h"
#include <map>
#include <memory.h>
#include "nucleotidetree.h"
#include "knownadapters.h"
#include <thread>
#include <atomic>
#include <vector>
#include <algorithm>
#include <array>
#include <cstdint>

// EV1 (F15): exact parallel adapter auto-detection. Every result equals the serial code's; see each function.
static bool ev1Enabled() { return getenv("FASTP_DISABLE_EV1") == NULL; }

// Runs f(t, lo, hi) on nthreads contiguous ranges of [0, n); range 0 runs on the calling thread.
template <class F> static void ev1ParallelFor(int nthreads, long n, F f) {
    nthreads = std::max(1, (int)std::min<long>(nthreads, std::max(1L, n)));
    std::vector<std::thread> th;
    for (int t = 1; t < nthreads; t++) th.emplace_back(f, t, n * t / nthreads, n * (t + 1) / nthreads);
    f(0, 0L, n / nthreads);
    for (auto& x : th) x.join();
}

// The body of the original per-adapter position scan: -1 if no position matches, else the mismatch count of the
// first matching position (counted over the whole compared length, as the original loop does when it matches).
static inline int ev1MatchAdapter(const char* rdata, int rlen, const char* adata, int alen) {
    const int matchReq = 8;
    const int allowOneMismatchForEach = 16;
    for (int pos = 0; pos < rlen - matchReq; pos++) {
        int cmplen = std::min(rlen - pos, alen);
        int allowedMismatch = cmplen / allowOneMismatchForEach;
        int mismatch = 0;
        bool matched = true;
        for (int i = 0; i < cmplen; i++) {
            if (adata[i] != rdata[i + pos]) {
                mismatch++;
                if (mismatch > allowedMismatch) { matched = false; break; }
            }
        }
        if (matched) return mismatch;
    }
    return -1;
}

// F17d: exact seeded replacement for ev1MatchAdapter over all adapters of one read (single-thread efficiency).
// Claim: if position pos matches (mismatches over c = min(rlen-pos, alen) <= c/16, pos < rlen-8), the alignment
// contains an exact 8-mer at some offset i with i+8 <= c. Proof: alen >= 19 and pos <= rlen-9 give c >= 9. If c < 16 the
// allowance is 0 and the whole alignment (>= 9 bases) is exact. If c >= 16, m = c/16 mismatches, and splitting [0,c)
// into m+1 near-equal parts leaves one part with no mismatch; each part has length >= floor(c/(m+1)) >= 8 because
// c/(m+1) >= 16c/(c+16) >= 8 for c >= 16. Adapters are pure A/C/G/T, so the read window must be pure A/C/G/T too
// (byte compare, as stock). Hence every matching pos appears as q - i for a read 8-mer at q equal to the adapter 8-mer
// at i, and the smallest candidate that passes stock's own compare is stock's first matching pos.
namespace {
struct AdapterSeedIndex {
    std::vector<int> start;              // 65537 CSR offsets by 2-bit-packed 8-mer
    std::vector<uint32_t> ent;           // (adapter << 8) | offset
    void build(const std::vector<const string*>& ad) {
        start.assign(65537, 0);
        std::vector<std::pair<int, uint32_t>> tmp;
        for (size_t a = 0; a < ad.size(); a++) {
            const string& s = *ad[a];
            for (int i = 0; i + 8 <= (int)s.size() && i < 256; i++) {
                int code = 0; bool ok = true;
                for (int k = 0; k < 8; k++) {
                    const char c = s[i + k]; int v = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1;
                    if (v < 0) { ok = false; break; }
                    code = (code << 2) | v;
                }
                if (ok) tmp.push_back(std::make_pair(code, (uint32_t)((a << 8) | (unsigned)i)));
            }
        }
        for (auto& e : tmp) start[e.first + 1]++;
        for (int k = 0; k < 65536; k++) start[k + 1] += start[k];
        ent.resize(tmp.size());
        std::vector<int> fill(start.begin(), start.end() - 1);
        for (auto& e : tmp) ent[fill[e.first]++] = e.second;
    }
};
// out[a] = ev1MatchAdapter(read, adapter a) for every a with active[a] and alen < rlen; others are left untouched.
static void ev1MatchAllSeeded(const AdapterSeedIndex& ix, const std::vector<const string*>& ad, const std::vector<char>& active,
                              const char* rdata, int rlen, short* out, std::vector<uint64_t>& cand) {
    const int matchReq = 8;
    cand.clear();
    int code = 0, valid = 0;
    for (int q = 0; q < rlen; q++) {
        const char c = rdata[q]; int v = c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : -1;
        if (v < 0) { valid = 0; code = 0; continue; }
        code = ((code << 2) | v) & 0xFFFF; valid++;
        if (valid < 8) continue;
        const int q0 = q - 7;                                   // window start
        for (int e = ix.start[code], ee = ix.start[code + 1]; e < ee; e++) {
            const uint32_t x = ix.ent[e]; const int a = (int)(x >> 8), i = (int)(x & 255);
            const int pos = q0 - i;
            if (pos < 0 || pos >= rlen - matchReq || !active[a]) continue;
            cand.push_back(((uint64_t)a << 32) | (uint32_t)pos);
        }
    }
    std::sort(cand.begin(), cand.end());
    int done = -1;                                              // adapter already resolved for this read
    for (size_t k = 0; k < cand.size(); k++) {
        const int a = (int)(cand[k] >> 32), pos = (int)(uint32_t)cand[k];
        if (a == done) continue;
        if (k && cand[k] == cand[k - 1]) continue;
        const string& s = *ad[a]; const int alen = (int)s.size(); const char* adata = s.c_str();
        if (alen >= rlen) { done = a; continue; }               // stock skips adapters not shorter than the read
        // stock's compare at this pos (identical to ev1MatchAdapter's inner loop)
        const int cmplen = std::min(rlen - pos, alen);
        const int allowedMismatch = cmplen / 16;
        int mismatch = 0; bool matched = true;
        for (int i = 0; i < cmplen; i++)
            if (adata[i] != rdata[i + pos] && ++mismatch > allowedMismatch) { matched = false; break; }
        if (matched) { out[a] = (short)mismatch; done = a; }
    }
}
}

Evaluator::Evaluator(Options* opt){
    mOptions = opt;
}


Evaluator::~Evaluator(){
}

bool Evaluator::isTwoColorSystem() {
    FastqReader reader(mOptions->in1, true, false, 0, true, true);   // F12: small first buffer

    Read* r = reader.read();

    if(!r)
        return false;

    // Two-color system instrument prefixes
    // See https://github.com/OpenGene/fastp/pull/508 for a detailed discussion
    const vector<string> twoColorPrefixes = {
        "@FS",  // iSeq 100
        "@MN", "@SH",  // MiniSeq
        "@NS", "@NB",  // NextSeq 500/550
        "@NDX",  // NextSeq 550DX
        "@VL", "@VH",  // NextSeq 1000/2000
        "@A", "@NA",  // NovaSeq 6000
        "@LH"  // NovaSeq X
    };

    for (const string& prefix : twoColorPrefixes) {
        if (starts_with(r->mName, prefix)) {
            delete r;
            return true;
        }
    }

    delete r;
    return false;
}

void Evaluator::evaluateSeqLen() {
    if(!mOptions->in1.empty())
        mOptions->seqLen1 = computeSeqLen(mOptions->in1);
    if(!mOptions->in2.empty())
        mOptions->seqLen2 = computeSeqLen(mOptions->in2);
}

int Evaluator::computeSeqLen(string filename) {
    FastqReader reader(filename, true, false, 0, true, true);   // F12: small first buffer

    long records = 0;
    bool reachedEOF = false;

    // get seqlen
    int seqlen=0;
    while(records < 1000) {
        Read* r = reader.read();
        if(!r) {
            reachedEOF = true;
            break;
        }
        int rlen = r->length();
        if(rlen > seqlen)
            seqlen = rlen;
        records ++;
        delete r;
    }

    return seqlen;
}

void Evaluator::computeOverRepSeq(string filename, map<string, long>& hotseqs, int seqlen) {
    FastqReader reader(filename, true, false, 0, true);

    map<string, long> seqCounts;

    const long BASE_LIMIT = 151 * 10000;
    long records = 0;
    long bases = 0;
    bool reachedEOF = false;

    while(bases < BASE_LIMIT) {
        Read* r = reader.read();
        if(!r) {
            reachedEOF = true;
            break;
        }
        int rlen = r->length();
        bases += rlen;
        records ++;
        // 10, 20, 40, 80, 150

        int steps[5] = {10, 20, 40, 100, min(150,seqlen-2)};
        
        for(int s=0; s<5; s++) {
            int step = steps[s];
            for(int i=0; i<rlen-step; i++) {
                string seq = r->mSeq->substr(i, step);
                if(seqCounts.count(seq)>0)
                    seqCounts[seq]++;
                else
                    seqCounts[seq]=1;
            }
        }

        delete r;
    }
    
    map<string, long>::iterator iter;
    for(iter = seqCounts.begin(); iter!=seqCounts.end(); iter++) {
        string seq = iter->first;
        long count = iter->second;

        if(seq.length() >= seqlen-1) {
            if(count >= 3) {
                hotseqs[seq]=count;
            }
        } else if(seq.length() >= 100) {
            if(count >= 5) {
                hotseqs[seq]=count;
            }
        } else if(seq.length() >= 40) {
            if(count >= 20) {
                hotseqs[seq]=count;
            }
        } else if(seq.length() >= 20) {
            if(count >= 100) {
                hotseqs[seq]=count;
            }
        } else if(seq.length() >= 10) {
            if(count >= 500) {
                hotseqs[seq]=count;
            }
        }
    }

    // remove substrings
    map<string, long>::iterator iter2;
    iter = hotseqs.begin(); 
    while(iter!=hotseqs.end()) {
        string seq = iter->first;
        long count = iter->second;
        bool isSubString = false;
        for(iter2 = hotseqs.begin(); iter2!=hotseqs.end(); iter2++) {
            string seq2 = iter2->first;
            long count2 = iter2->second;
            if(seq != seq2 && seq2.find(seq) != string::npos && count / count2 < 10) {
                isSubString = true;
                break;
            }
        }
        if(isSubString) {
            hotseqs.erase(iter++);
        } else {
            iter++;
        }
    }

    // output for test
    /*for(iter = hotseqs.begin(); iter!=hotseqs.end(); iter++) {
        cerr << iter->first << ": " << iter->second << endl;
    }*/
}

void Evaluator::evaluateOverRepSeqs() {
    if(!mOptions->in1.empty())
        computeOverRepSeq(mOptions->in1, mOptions->overRepSeqs1, mOptions->seqLen1);
    if(!mOptions->in2.empty())
        computeOverRepSeq(mOptions->in2, mOptions->overRepSeqs2, mOptions->seqLen2);
}

void Evaluator::evaluateReadNum(long& readNum) {
    FastqReader reader(mOptions->in1, true, false, 0, true);

    const long READ_LIMIT = 512*1024;
    const long BASE_LIMIT = 151 * 512*1024;
    long records = 0;
    long bases = 0;
    size_t firstReadPos = 0;

    size_t bytesRead;
    size_t bytesTotal;

    bool reachedEOF = false;
    bool first = true;
    while(records < READ_LIMIT && bases < BASE_LIMIT) {
        Read* r = reader.read();
        if(!r) {
            reachedEOF = true;
            break;
        }
        if(first) {
            reader.getBytes(bytesRead, bytesTotal);
            firstReadPos = bytesRead;
            first = false;
        }
        records++;
        bases += r->length();
        delete r;
    }

    readNum = 0;
    if(reachedEOF){
        readNum = records;
    } else if(records>0) {
        // by the way, update readNum so we don't need to evaluate it if splitting output is enabled
        reader.getBytes(bytesRead, bytesTotal);
        double bytesPerRead = (double)(bytesRead - firstReadPos) / (double) records;
        // increase it by 1% since the evaluation is usually a bit lower due to bad quality causes lower compression rate
        readNum = (long) (bytesTotal*1.01 / bytesPerRead);
    }
}

string Evaluator::checkKnownAdaptersOrig(Read** reads, long num) {
    map<string, string> knownAdapters = getKnownAdapter();
    map<string, int> possibleCounts;
    map<string, int> mismatches;

    // for performance, up to 100k reads and 100M bases
    const int MAX_CHECK_READS = 100000;
    const int MAX_CHECK_BASES = MAX_CHECK_READS*1000;
    // if we hit for 1000 times, then we exit
    const int MAX_HIT = 1000;

    const int matchReq = 8;
    const int allowOneMismatchForEach = 16;

    map<string, string>::iterator iter;

    for(iter = knownAdapters.begin(); iter!= knownAdapters.end(); iter++) {
        string adapter = iter->first;
        possibleCounts[adapter] = 0;
        mismatches[adapter] = 0;
    }

    long checkedReads = 0;
    long checkedBases = 0;
    int curMaxCount = 0;
    for (long i=0; i<num; i++) {
        Read* r = reads[i];
        const char* rdata = r->mSeq->c_str();
        int rlen = r->length();

        checkedReads++;
        checkedBases+= rlen;
        if(checkedReads > MAX_CHECK_READS || checkedBases > MAX_CHECK_BASES)
            break;
        if(curMaxCount > MAX_HIT)
            break;
        for(iter = knownAdapters.begin(); iter!= knownAdapters.end(); iter++) {
            string adapter = iter->first;
            const char* adata = adapter.c_str();
            int alen = adapter.length();
            if(alen >= rlen)
                continue;
            // this one is not the candidate, skip it for speedup
            if(curMaxCount > 20 && possibleCounts[adapter] <curMaxCount/10) {
                continue; 
            }
            for(int pos = 0; pos<rlen-matchReq; pos++) {
                int cmplen = min(rlen - pos, alen);
                int allowedMismatch = cmplen/allowOneMismatchForEach;
                int mismatch = 0;
                bool matched = true;
                for(int i=0; i<cmplen; i++) {
                    if( adata[i] != rdata[i+pos] ){
                        mismatch++;
                        if(mismatch > allowedMismatch) {
                            matched = false;
                            break;
                        }
                    }
                }
                if(matched) {
                    possibleCounts[adapter]++;
                    if(curMaxCount < possibleCounts[adapter])
                        curMaxCount = possibleCounts[adapter];
                    mismatches[adapter] += mismatch;
                    break;
                }
            }
        }
    }

    string adapter = "";
    int maxCount = 0;
    map<string, int>::iterator iter2;
    for(iter2 = possibleCounts.begin(); iter2 != possibleCounts.end(); iter2++) {
        if(iter2->second > maxCount) {
            adapter = iter2->first;
            maxCount = iter2->second;
        }
    }
    if(maxCount > checkedReads/50 || (maxCount > checkedReads/200 && mismatches[adapter] < checkedReads)) {
        cerr << knownAdapters[adapter] << endl;
        cerr << adapter << endl;
        return adapter;
    }
    return "";
}

// EV1: the serial loop's state (counts, curMaxCount, the skip rule, the 100k-read / 100M-base caps and the
// 1000-hit stop) is replayed in the original read and adapter order. Only the (read, adapter) match results, which
// do not depend on that state, are computed ahead, in parallel blocks of reads; results the replay skips are unused.
string Evaluator::checkKnownAdapters(Read** reads, long num) {
    if (!ev1Enabled())
        return checkKnownAdaptersOrig(reads, num);
    map<string, string> knownAdapters = getKnownAdapter();
    std::vector<const string*> ad;
    for (map<string, string>::iterator it = knownAdapters.begin(); it != knownAdapters.end(); it++) ad.push_back(&it->first);
    const int NA = (int)ad.size();
    // F17d: seeded exact matcher (see ev1MatchAllSeeded); FASTP_DISABLE_SEEDS=1 keeps the per-position scan
    const bool useSeeds = getenv("FASTP_DISABLE_SEEDS") == NULL;
    AdapterSeedIndex seedIx;
    if (useSeeds) seedIx.build(ad);
    const int MAX_CHECK_READS = 100000;
    const int MAX_CHECK_BASES = MAX_CHECK_READS*1000;
    const int MAX_HIT = 1000;
    std::vector<int> possibleCounts(NA, 0), mismatches(NA, 0);
    long checkedReads = 0;
    long checkedBases = 0;
    int curMaxCount = 0;
    // Blocks start small and double up to 8192 reads, so the skip state below is established early.
    // An adapter that the skip rule skips at some read stays skipped for every later read: curMaxCount never
    // decreases and a skipped adapter's count no longer increases. Adapters skipped at a block's start are therefore
    // not computed for that block (the replay never reads their results); this keeps EV1's total work close to the
    // serial code's.
    long BLK = 256;
    std::vector<short> res;
    std::vector<int> act;
    bool stop = false;
    for (long b0 = 0; b0 < num && !stop; b0 += BLK, BLK = std::min(BLK * 2, 8192L)) {
        const long b1 = std::min(num, b0 + BLK);
        const long c1 = std::min(b1, (long)MAX_CHECK_READS);   // reads at index >= 100000 are never matched
        res.assign((size_t)(b1 - b0) * NA, -1);
        act.clear();
        for (int a = 0; a < NA; a++)
            if (!(curMaxCount > 20 && possibleCounts[a] < curMaxCount/10)) act.push_back(a);
        if (c1 > b0 && !act.empty()) {
            std::vector<char> active(NA, 0);
            for (size_t q = 0; q < act.size(); q++) active[act[q]] = 1;
            ev1ParallelFor(mOptions ? mOptions->thread : 1, c1 - b0, [&](int, long lo, long hi) {
                std::vector<uint64_t> cand;
                for (long k = lo; k < hi; k++) {
                    Read* r = reads[b0 + k];
                    const char* rdata = r->mSeq->c_str();
                    const int rlen = r->length();
                    short* out = &res[(size_t)k * NA];
                    if (useSeeds) {
                        ev1MatchAllSeeded(seedIx, ad, active, rdata, rlen, out, cand);   // F17d: same results
                        continue;
                    }
                    for (size_t q = 0; q < act.size(); q++) {
                        const int a = act[q];
                        const int alen = (int)ad[a]->length();
                        if (alen >= rlen) continue;
                        out[a] = (short)ev1MatchAdapter(rdata, rlen, ad[a]->c_str(), alen);
                    }
                }
            });
        }
        for (long i = b0; i < b1; i++) {
            Read* r = reads[i];
            int rlen = r->length();
            checkedReads++;
            checkedBases += rlen;
            if (checkedReads > MAX_CHECK_READS || checkedBases > MAX_CHECK_BASES) { stop = true; break; }
            if (curMaxCount > MAX_HIT) { stop = true; break; }
            const short* m = &res[(size_t)(i - b0) * NA];
            for (int a = 0; a < NA; a++) {
                if ((int)ad[a]->length() >= rlen)
                    continue;
                if (curMaxCount > 20 && possibleCounts[a] < curMaxCount/10)
                    continue;
                // (a is active here, so it was active at the block start and its result was computed)
                if (m[a] >= 0) {
                    possibleCounts[a]++;
                    if (curMaxCount < possibleCounts[a])
                        curMaxCount = possibleCounts[a];
                    mismatches[a] += m[a];
                }
            }
        }
    }
    string adapter = "";
    int maxCount = 0;
    int mm = 0;   // mismatches[""] is 0 in the original when no adapter was counted
    for (int a = 0; a < NA; a++) {
        if (possibleCounts[a] > maxCount) { adapter = *ad[a]; maxCount = possibleCounts[a]; mm = mismatches[a]; }
    }
    if (getenv("FASTP_EV1_CHECK")) {
        string ref = checkKnownAdaptersOrig(reads, num);
        string mine = (maxCount > checkedReads/50 || (maxCount > checkedReads/200 && mm < checkedReads)) ? adapter : "";
        if (ref != mine) error_exit("EV1 check: known-adapter result differs from the original (" + ref + " vs " + mine + ")");
        cerr << "EV1 check: known-adapter result equal (" << (ref.empty() ? string("none") : ref) << ", checkedReads " << checkedReads << ")" << endl;
        return ref;   // the original already printed its lines
    }
    if(maxCount > checkedReads/50 || (maxCount > checkedReads/200 && mm < checkedReads)) {
        cerr << knownAdapters[adapter] << endl;
        cerr << adapter << endl;
        return adapter;
    }
    return "";
}

string Evaluator::evalAdapterAndReadNum(long& readNum, bool isR2) {
    string filename = mOptions->in1;
    if(isR2)
        filename = mOptions->in2;
    // EV1: the reader is deleted after its last use below, so its inflate thread never overlaps the parallel phases
    FastqReader* readerPtr = new FastqReader(filename, true, false, 0, true);
    FastqReader& reader = *readerPtr;
    // stat up to 256K reads
    const long READ_LIMIT = 256*1024;
    const long BASE_LIMIT = 151 * READ_LIMIT;
    long records = 0;
    long bases = 0;
    size_t firstReadPos = 0;

    size_t bytesRead;
    size_t bytesTotal;

    Read** loadedReads = new Read*[READ_LIMIT];
    memset(loadedReads, 0, sizeof(Read*)*READ_LIMIT);
    bool reachedEOF = false;
    bool first = true;

    while(records < READ_LIMIT && bases < BASE_LIMIT) {
        Read* r = reader.read();
        if(!r) {
            reachedEOF = true;
            break;
        }
        if(first) {
            reader.getBytes(bytesRead, bytesTotal);
            firstReadPos = bytesRead;
            first = false;
        }
        int rlen = r->length();
        bases += rlen;
        loadedReads[records] = r;
        records++;
    }

    readNum = 0;
    if(reachedEOF){
        readNum = records;
    } else if(records>0) {
        // by the way, update readNum so we don't need to evaluate it if splitting output is enabled
        reader.getBytes(bytesRead, bytesTotal);
        double bytesPerRead = (double)(bytesRead - firstReadPos) / (double) records;
        // increase it by 1% since the evaluation is usually a bit lower due to bad quality causes lower compression rate
        readNum = (long) (bytesTotal*1.01 / bytesPerRead);
    }
    delete readerPtr;

    // we need at least 10000 valid records to evaluate
    if(records < 10000) {
        for(int r=0; r<records; r++) {
            delete loadedReads[r];
            loadedReads[r] = NULL;
        }
        delete[] loadedReads;
        return "";
    }

    string knownAdapter = checkKnownAdapters(loadedReads, records);
     if(knownAdapter.size() > 8) {
        for(int r=0; r<records; r++) {
            delete loadedReads[r];
            loadedReads[r] = NULL;
        }
        delete[] loadedReads;
        return knownAdapter;
    }

    // we have to shift last cycle for evaluation since it is so noisy, especially for Illumina data
    const int shiftTail = max(1, mOptions->trim.tail1);

    // why we add trim_tail here? since the last cycle are usually with low quality and should be trimmed
    const int keylen = 10;
    int size = 1 << (keylen*2 );
    unsigned int* counts = new unsigned int[size];
    memset(counts, 0, sizeof(unsigned int)*size);
    if (ev1Enabled()) {
        // EV1: the same increments from every thread (relaxed atomic adds; the final counts are order-independent)
        std::atomic<unsigned int>* acounts = reinterpret_cast<std::atomic<unsigned int>*>(counts);
        static_assert(sizeof(std::atomic<unsigned int>) == sizeof(unsigned int), "atomic layout");
        ev1ParallelFor(mOptions->thread, records, [&](int, long lo, long hi) {
            for (long i = lo; i < hi; i++) {
                Read* r = loadedReads[i];
                int key = -1;
                for (int pos = 20; pos <= r->length()-keylen-shiftTail; pos++) {
                    key = seq2int(r->mSeq, pos, keylen, key);
                    if (key >= 0)
                        acounts[key].fetch_add(1, std::memory_order_relaxed);
                }
            }
        });
    } else
    for(int i=0; i<records; i++) {
        Read* r = loadedReads[i];
        const char* data = r->mSeq->c_str();
        int key = -1;
        for(int pos = 20; pos <= r->length()-keylen-shiftTail; pos++) {
            key = seq2int(r->mSeq, pos, keylen, key);
            if(key >= 0) {
                counts[key]++;
            }
        }
    }

    // set AAAAAAAAAA = 0;
    counts[0] = 0;

    // get the top N
    const int topnum = 10;
    int topkeys[topnum] = {0};
    long total = 0;
    for(int k=0; k<size; k++) {
        int atcg[4] = {0};
        for(int i=0; i<keylen; i++) {
            int baseOfBit = (k >> (i*2)) & 0x03;
            atcg[baseOfBit]++;
        }
        bool lowComplexity = false;
        for(int b=0; b<4; b++) {
            if(atcg[b] >= keylen-4)
                lowComplexity=true;
        }
        if(lowComplexity)
            continue;
        // too many GC
        if(atcg[2] + atcg[3] >= keylen-2)
            continue;

        // starts with GGGG
        if( k>>12 == 0xff)
            continue;

        unsigned int val = counts[k];
        total += val;
        for(int t=topnum-1; t>=0; t--) {
            // reach the middle
            if(val < counts[topkeys[t]]){
                if(t<topnum-1) {
                    for(int m=topnum-1; m>t+1; m--) {
                        topkeys[m] = topkeys[m-1];
                    }
                    topkeys[t+1] = k;
                }
                break;
            } else if(t == 0) { // reach the top
                for(int m=topnum-1; m>t; m--) {
                    topkeys[m] = topkeys[m-1];
                }
                topkeys[t] = k;
            }
        }
    }

    const int FOLD_THRESHOLD = 20;
    // EV1: the seeds the loop below can pass to getAdapterWithSeed() (same filters, no side effects), and every
    // (read, position) where each occurs within getAdapterWithSeed()'s scan range, in read then position order.
    std::vector<int> ev1Seeds;
    std::vector<std::vector<std::pair<int, int> > > ev1Occ;
    const bool ev1 = ev1Enabled();
    if (ev1) {
        for(int t=0; t<topnum; t++) {
            int key = topkeys[t];
            string seq = int2seq(key, keylen);
            if(key == 0)
                continue;
            long count = counts[key];
            if(count<10 || count*size < total * FOLD_THRESHOLD)
                break;
            int diff = 0;
            for(int s=0; s<seq.length() - 1; s++) {
                if(seq[s] != seq[s+1])
                    diff++;
            }
            if(diff <3)
                continue;
            if (std::find(ev1Seeds.begin(), ev1Seeds.end(), key) == ev1Seeds.end()) ev1Seeds.push_back(key);
        }
        if (!ev1Seeds.empty()) {
            const int MAX_SEARCH_LENGTH = 500;   // as in getAdapterWithSeed()
            const int nt = std::max(1, (int)std::min<long>(mOptions->thread, records));
            std::vector<std::vector<std::vector<std::pair<int, int> > > > part(nt,
                std::vector<std::vector<std::pair<int, int> > >(ev1Seeds.size()));
            ev1ParallelFor(nt, records, [&](int t, long lo, long hi) {
                for (long i = lo; i < hi; i++) {
                    Read* r = loadedReads[i];
                    int key = -1;
                    for (int pos = 20; pos <= r->length()-keylen-shiftTail && pos < MAX_SEARCH_LENGTH; pos++) {
                        key = seq2int(r->mSeq, pos, keylen, key);
                        if (key < 0) continue;
                        for (size_t q = 0; q < ev1Seeds.size(); q++)
                            if (key == ev1Seeds[q]) part[t][q].push_back(std::make_pair((int)i, pos));
                    }
                }
            });
            ev1Occ.resize(ev1Seeds.size());
            for (size_t q = 0; q < ev1Seeds.size(); q++)
                for (int t = 0; t < nt; t++)
                    ev1Occ[q].insert(ev1Occ[q].end(), part[t][q].begin(), part[t][q].end());
        }
    }
    for(int t=0; t<topnum; t++) {
        int key = topkeys[t];
        string seq = int2seq(key, keylen);
        if(key == 0)
            continue;
        long count = counts[key];
        if(count<10 || count*size < total * FOLD_THRESHOLD)
            break;
        // skip low complexity seq
        int diff = 0;
        for(int s=0; s<seq.length() - 1; s++) {
            if(seq[s] != seq[s+1])
                diff++;
        }
        if(diff <3){
            continue;
        }
        string adapter;
        if (ev1) {
            size_t q = std::find(ev1Seeds.begin(), ev1Seeds.end(), key) - ev1Seeds.begin();
            if (q == ev1Seeds.size()) error_exit("EV1: seed missing from the precomputed set");
            adapter = getAdapterWithSeedOcc(key, loadedReads, ev1Occ[q], keylen);
            if (getenv("FASTP_EV1_CHECK")) {
                string ref = getAdapterWithSeed(key, loadedReads, records, keylen);
                if (ref != adapter) error_exit("EV1 check: seed result differs from the original");
                cerr << "EV1 check: seed " << int2seq(key, keylen) << " result equal (" << (ref.empty() ? string("none") : ref) << ")" << endl;
            }
        } else
            adapter = getAdapterWithSeed(key, loadedReads, records, keylen);
        if(!adapter.empty()){
            delete[] counts;
            for(int r=0; r<records; r++) {
                delete loadedReads[r];
                loadedReads[r] = NULL;
            }
            delete[] loadedReads;
            return adapter;
        }
    }

    delete[] counts;
    for(int r=0; r<records; r++) {
        delete loadedReads[r];
        loadedReads[r] = NULL;
    }
    delete[] loadedReads;
    return "";

}

string Evaluator::getAdapterWithSeed(int seed, Read** loadedReads, long records, int keylen) {
    // we have to shift last cycle for evaluation since it is so noisy, especially for Illumina data
    const int shiftTail = max(1, mOptions->trim.tail1);
    const int MAX_SEARCH_LENGTH = 500;
    NucleotideTree forwardTree(mOptions);
    // forward search
    for(int i=0; i<records; i++) {
        Read* r = loadedReads[i];
        const char* data = r->mSeq->c_str();
        int key = -1;
        for(int pos = 20; pos <= r->length()-keylen-shiftTail && pos <MAX_SEARCH_LENGTH; pos++) {
            key = seq2int(r->mSeq, pos, keylen, key);
            if(key == seed) {
                forwardTree.addSeq(r->mSeq->substr(pos+keylen, r->length()-keylen-shiftTail-pos));
            }
        }
    }
    bool reachedLeaf = true;
    string forwardPath = forwardTree.getDominantPath(reachedLeaf);

    NucleotideTree backwardTree(mOptions);
    // backward search
    for(int i=0; i<records; i++) {
        Read* r = loadedReads[i];
        const char* data = r->mSeq->c_str();
        int key = -1;
        for(int pos = 20; pos <= r->length()-keylen-shiftTail && pos <MAX_SEARCH_LENGTH; pos++) {
            key = seq2int(r->mSeq, pos, keylen, key);
            if(key == seed) {
                string seq =  r->mSeq->substr(0, pos);
                string rcseq = reverse(seq);
                backwardTree.addSeq(rcseq);
            }
        }
    }
    string backwardPath = backwardTree.getDominantPath(reachedLeaf);

    string adapter = reverse(backwardPath) + int2seq(seed, keylen) + forwardPath;
    if(adapter.length()>60)
        adapter.resize(60);

    string matchedAdapter = matchKnownAdapter(adapter);
    if(!matchedAdapter.empty()) {
        map<string, string> knownAdapters = getKnownAdapter();
        cerr << knownAdapters[matchedAdapter] << endl << matchedAdapter << endl;
        return matchedAdapter;
    } else {
        if(reachedLeaf) {
            cerr << adapter << endl;
            return adapter;
        } else {
            return "";
        }
    }
}

// EV1: identical to getAdapterWithSeed() except that the forward and backward scans visit only the precomputed
// occurrences of the seed (the positions where the original scans find key == seed), in the same order.
// F19 (from Codex's research, experiments/research/IMPLEMENTATION_HANDOFFS.md "S7 de novo adapter consensus by stable
// filtering"; checker experiments/research/dominant_path_check.cpp): NucleotideTree::getDominantPath() without building
// the tree. At each depth the active occurrences are exactly those that reached the current trie node, so the eight
// counts (byte & 7, 'N' skipped) are its child counts and the first counted byte is the one the trie stored. Stable
// compaction keeps the winning child's occurrences. Same < 50 support stop, same >= 0.95 dominance test, same leaf flag.
namespace {
struct SeedSpan {
    const string* read;
    int begin, end;
};
string selectDominantPath(const std::vector<SeedSpan>& spans, bool backwards, bool& leaf) {
    std::vector<size_t> active(spans.size());
    for (size_t i = 0; i < spans.size(); ++i) active[i] = i;
    string path;
    for (int depth = 0; ; ++depth) {
        std::array<int, 8> counts{};
        std::array<char, 8> first{};
        auto next = [&](size_t i) -> int {
            const SeedSpan& span = spans[i];
            if (depth >= span.end - span.begin) return -1;
            const int index = backwards ? span.end - 1 - depth : span.begin + depth;
            const unsigned char c = (*span.read)[index];
            return c == 'N' ? -1 : c;
        };
        int total = 0;
        for (size_t i : active) {
            const int c = next(i);
            if (c < 0) continue;
            if (counts[c & 7]++ == 0) first[c & 7] = static_cast<char>(c);
            ++total;
        }
        if (total < 50) return path;
        int slot = 0;
        while (slot < 8 && counts[slot] / static_cast<double>(total) < 0.95) ++slot;
        if (slot == 8) { leaf = false; return path; }
        path.push_back(first[slot]);
        active.erase(std::remove_if(active.begin(), active.end(), [&](size_t i) {
            const int c = next(i);
            return c < 0 || (c & 7) != slot;
        }), active.end());
    }
}
}  // namespace

string Evaluator::getAdapterWithSeedOcc(int seed, Read** loadedReads, const std::vector<std::pair<int, int> >& occ, int keylen) {
    const int shiftTail = max(1, mOptions->trim.tail1);
    if (!getenv("FASTP_DISABLE_STABLE_FILTER")) {
        // Every occurrence satisfies pos <= length - keylen - shiftTail (the scan range), so the forward span is the
        // stock substr(pos + keylen, length - keylen - shiftTail - pos) and the backward span is substr(0, pos) read
        // in reverse.
        std::vector<SeedSpan> spans;
        spans.reserve(occ.size());
        for (size_t k = 0; k < occ.size(); k++) {
            Read* r = loadedReads[occ[k].first];
            spans.push_back({r->mSeq, occ[k].second + keylen, r->length() - shiftTail});
        }
        bool reachedLeaf = true;
        string forwardPath = selectDominantPath(spans, false, reachedLeaf);
        spans.clear();
        for (size_t k = 0; k < occ.size(); k++)
            spans.push_back({loadedReads[occ[k].first]->mSeq, 0, occ[k].second});
        string backwardPath = selectDominantPath(spans, true, reachedLeaf);
        return finishSeedAdapter(seed, keylen, forwardPath, backwardPath, reachedLeaf);
    }
    NucleotideTree forwardTree(mOptions);
    for (size_t k = 0; k < occ.size(); k++) {
        Read* r = loadedReads[occ[k].first];
        const int pos = occ[k].second;
        forwardTree.addSeq(r->mSeq->substr(pos+keylen, r->length()-keylen-shiftTail-pos));
    }
    bool reachedLeaf = true;
    string forwardPath = forwardTree.getDominantPath(reachedLeaf);

    NucleotideTree backwardTree(mOptions);
    for (size_t k = 0; k < occ.size(); k++) {
        Read* r = loadedReads[occ[k].first];
        const int pos = occ[k].second;
        string seq =  r->mSeq->substr(0, pos);
        string rcseq = reverse(seq);
        backwardTree.addSeq(rcseq);
    }
    string backwardPath = backwardTree.getDominantPath(reachedLeaf);
    return finishSeedAdapter(seed, keylen, forwardPath, backwardPath, reachedLeaf);
}

// The tail of getAdapterWithSeedOcc(), shared by the tree and the stable-filter paths (unchanged stock logic).
string Evaluator::finishSeedAdapter(int seed, int keylen, const string& forwardPath, const string& backwardPath, bool reachedLeaf) {
    string adapter = reverse(backwardPath) + int2seq(seed, keylen) + forwardPath;
    if(adapter.length()>60)
        adapter.resize(60);

    string matchedAdapter = matchKnownAdapter(adapter);
    if(!matchedAdapter.empty()) {
        map<string, string> knownAdapters = getKnownAdapter();
        if (!getenv("FASTP_EV1_CHECK")) cerr << knownAdapters[matchedAdapter] << endl << matchedAdapter << endl;
        return matchedAdapter;
    } else {
        if(reachedLeaf) {
            if (!getenv("FASTP_EV1_CHECK")) cerr << adapter << endl;
            return adapter;
        } else {
            return "";
        }
    }
}

string Evaluator::matchKnownAdapter(string seq) {
    map<string, string> knownAdapters = getKnownAdapter();
    map<string, string>::iterator iter;
    for(iter = knownAdapters.begin(); iter != knownAdapters.end(); iter++) {
        string adapter = iter->first;
        string desc = iter->second;
        if(seq.length()<adapter.length()) {
            continue;
        }
        int diff = 0;
        for(int i=0; i<adapter.length() && i<seq.length(); i++) {
            if(adapter[i] != seq[i])
                diff++;
        }
        if(diff == 0)
            return adapter;
    }
    return "";
}

string Evaluator::int2seq(unsigned int val, int seqlen) {
    char bases[4] = {'A', 'T', 'C', 'G'};
    string ret(seqlen, 'N');
    int done = 0;
    while(done < seqlen) {
        ret[seqlen - done - 1] = bases[val & 0x03];
        val = (val >> 2);
        done++;
    }
    return ret;
}

int Evaluator::seq2int(string* seq, int pos, int keylen, int lastVal) {
    return seq2int(*seq, pos, keylen, lastVal);
}

int Evaluator::seq2int(string& seq, int pos, int keylen, int lastVal) {
    int rlen = seq.length();
    if(lastVal >= 0) {
        const int mask = (1 << (keylen*2 )) - 1;
        int key = (lastVal<<2) & mask;
        char base = seq[pos + keylen - 1];
        switch (base) {
            case 'A':
                key += 0;
                break;
            case 'T':
                key += 1;
                break;
            case 'C':
                key += 2;
                break;
            case 'G':
                key += 3;
                break;
            default:
                // N or anything else
                return -1;
        }
        return key;
    } else {
        int key = 0;
        for(int i=pos; i<keylen+pos; i++) {
            key = (key << 2);
            char base = seq[i];
            switch (base) {
                case 'A':
                    key += 0;
                    break;
                case 'T':
                    key += 1;
                    break;
                case 'C':
                    key += 2;
                    break;
                case 'G':
                    key += 3;
                    break;
                default:
                    // N or anything else
                    return -1;
            }
        }
        return key;
    }
}

bool Evaluator::test() {
    Evaluator eval(NULL);
    string s = "ATCGATCGAT";
    cerr << eval.int2seq(eval.seq2int(s, 0, 10, -1), 10) << endl;
    return eval.int2seq(eval.seq2int(s, 0, 10, -1), 10) == s;
}
