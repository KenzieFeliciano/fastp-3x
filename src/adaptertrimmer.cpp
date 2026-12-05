#include "adaptertrimmer.h"
#include "matcher.h"
#include "simd.h"
#include <climits>
#include <cstring>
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

#if defined(__ARM_NEON) || defined(__ARM_NEON__)
#include <arm_neon.h>
#define FASTP_AT_NEON 1
#endif

#ifdef FASTP_AT_NEON
// F21: firstOneGapMatch for cmax <= 112 with 16-lane int8 vectors; same result. With
//   e1[j] = ins[j] != nor[j], e2[j] = ins[j+1] != nor[j] (j = 0 .. cmax-1; ins is read up to index cmax, nor up to
//   cmax-1, exactly the bytes firstOneGapMatch reads) and inclusive scans Pi[j] = e1[0..j], Si[j] = e2[0..j]:
//   P(i) = Pi[i-1], S(i) = Si[i-1], so P(i) - S(i) = Di[i-1] with Di = Pi - Si, and
//   M[c] = min_{1<=i<=c-1} (P(i) - S(i)) = Mi[c-2] with Mi the inclusive prefix minimum of Di.
// Match at c (2 <= c <= cmax) iff Si[c-1] + Mi[c-2] <= c/8 - 1. All values lie in [-112, 113]: int8 is exact.
// The scalar pos loop visits c(pos) = min(cBase - pos, cCap) for pos = 0 .. posEnd-1, which is cmax at pos 0 and,
// below cmax, each c > cBase - posEnd once, at pos = cBase - c, in decreasing order. So the first matching pos
// belongs to the largest matching c among cmax and (max(2, cBase - posEnd + 1) .. cmax - 1).
#define FASTP_FOGM_VMAX 112
static inline int8x16_t fogmScanAdd(int8x16_t x) {
    const int8x16_t z = vdupq_n_s8(0);
    x = vaddq_s8(x, vextq_s8(z, x, 15));
    x = vaddq_s8(x, vextq_s8(z, x, 14));
    x = vaddq_s8(x, vextq_s8(z, x, 12));
    x = vaddq_s8(x, vextq_s8(z, x, 8));
    return x;
}
static inline int8x16_t fogmScanMin(int8x16_t x) {
    const int8x16_t inf = vdupq_n_s8(127);
    x = vminq_s8(x, vextq_s8(inf, x, 15));
    x = vminq_s8(x, vextq_s8(inf, x, 14));
    x = vminq_s8(x, vextq_s8(inf, x, 12));
    x = vminq_s8(x, vextq_s8(inf, x, 8));
    return x;
}
// F23: true when p[0 .. n) lies inside one 4 KiB page, so vector loads that run past the caller's bytes (into lanes
// that are masked off) cannot fault. Callers fall back to their padded copies otherwise.
static inline bool fastpSpanOk(const void* p, int n) {
    return n <= 4096 && (int)((uintptr_t)p & 4095) <= 4096 - n;
}

// F23: exact whole-call reject for firstOneGapMatch, read straight from the caller's bytes. For any c and any split i in
// [1, c-1], P(i) + S(c) - S(i) counts every k < c once, as e1[k] (k < i) or as e2[k] (k >= i), so
// S(c) + M(c) >= B(c) = #{k < c : e1[k] && e2[k]}. A match needs c/8 - 1 >= 0, so c >= 8. If B(8m) >= m for every m
// with 8m <= cmax, then for c in [8m, 8m+7] (c <= cmax): B(c) >= B(8m) >= m > c/8 - 1, so no c up to cmax, hence no
// pos, can match and firstOneGapMatch returns -1. Lanes k >= cmax are masked off; only groups inside [0, cmax) are
// summed. Reads ins[0 .. 16*nch + 16] and nor[0 .. 16*nch - 1] (nch = ceil(cmax / 16), cmax <= 64).
static inline bool fogmRejectAll(const char* ins, const char* nor, int cmax) {
    static const uint8_t IOTA[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const uint8x16_t iota = vld1q_u8(IOTA);
    const uint8_t* a = (const uint8_t*)ins;
    const uint8_t* n = (const uint8_t*)nor;
    uint64_t acc = 0;
    for (int t = 0; 16 * t < cmax; t++) {
        const uint8x16_t nv = vld1q_u8(n + 16 * t);
        const uint8x16_t eq = vorrq_u8(vceqq_u8(vld1q_u8(a + 16 * t), nv), vceqq_u8(vld1q_u8(a + 16 * t + 1), nv));
        const uint8x16_t live = vcltq_u8(vaddq_u8(iota, vdupq_n_u8((uint8_t)(16 * t))), vdupq_n_u8((uint8_t)cmax));
        const uint8x16_t b = vshrq_n_u8(vbicq_u8(live, eq), 7);
        const uint64x2_t g = vpaddlq_u32(vpaddlq_u16(vpaddlq_u8(b)));
        const int m0 = 2 * t + 1, m1 = 2 * t + 2;
        acc += vgetq_lane_u64(g, 0);
        if (8 * m0 > cmax) return true;
        if (acc < (uint64_t)m0) return false;
        acc += vgetq_lane_u64(g, 1);
        if (8 * m1 > cmax) return true;
        if (acc < (uint64_t)m1) return false;
    }
    return true;
}

static int firstOneGapMatchV(const char* ins, const char* nor, int cBase, int cCap, int posEnd) {
    if (posEnd <= 0) return -1;
    const int cmax = std::min(cBase, cCap);
    if (cmax < 2) return -1;
    if (cmax > FASTP_FOGM_VMAX) return firstOneGapMatch(ins, nor, cBase, cCap, posEnd);
    if (cmax <= 64 && fastpSpanOk(ins, 16 * ((cmax + 15) >> 4) + 17) && fastpSpanOk(nor, 16 * ((cmax + 15) >> 4)) &&
        fogmRejectAll(ins, nor, cmax))
        return -1;   // F23: exact reject, no copies
    const int nch = (cmax + 15) >> 4;
    // padded copies (bytes past the read ones only reach lanes j >= cmax, which no c uses)
    alignas(16) uint8_t ib[FASTP_FOGM_VMAX + 32], nb[FASTP_FOGM_VMAX + 32];
    memcpy(ib, ins, cmax + 1);
    memset(ib + cmax + 1, 0, 31);
    memcpy(nb, nor, cmax);
    memset(nb + cmax, 0, 32);
    alignas(16) int8_t Si[FASTP_FOGM_VMAX + 32], Mi[FASTP_FOGM_VMAX + 32];
    vst1q_s8(Si + 16 * nch, vdupq_n_s8(0));   // read (masked) by the last chunk of the second pass
    vst1q_s8(Mi + 16 * nch, vdupq_n_s8(0));
    int8x16_t cP = vdupq_n_s8(0), cS = vdupq_n_s8(0), cM = vdupq_n_s8(127);
    for (int t = 0; t < nch; t++) {
        const uint8x16_t n = vld1q_u8(nb + 16 * t);
        const int8x16_t e1 = vreinterpretq_s8_u8(vshrq_n_u8(vmvnq_u8(vceqq_u8(vld1q_u8(ib + 16 * t), n)), 7));
        const int8x16_t e2 = vreinterpretq_s8_u8(vshrq_n_u8(vmvnq_u8(vceqq_u8(vld1q_u8(ib + 16 * t + 1), n)), 7));
        const int8x16_t p = vaddq_s8(fogmScanAdd(e1), cP);
        const int8x16_t s = vaddq_s8(fogmScanAdd(e2), cS);
        const int8x16_t m = vminq_s8(fogmScanMin(vsubq_s8(p, s)), cM);
        vst1q_s8(Si + 16 * t, s);
        vst1q_s8(Mi + 16 * t, m);
        cP = vdupq_laneq_s8(p, 15); cS = vdupq_laneq_s8(s, 15); cM = vdupq_laneq_s8(m, 15);
    }
    // c = 2 + j for lane j of chunk u (j = 16u + lane): needs Si[j + 1] and Mi[j]
    const int lo = std::max(2, cBase - posEnd + 1);
    static const int8_t IOTA[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const int8x16_t iota = vld1q_s8(IOTA);
    for (int u = (cmax - 2) >> 4; u >= 0; u--) {
        const int8x16_t c = vaddq_s8(iota, vdupq_n_s8((int8_t)(16 * u + 2)));
        const int8x16_t thr = vsubq_s8(vshrq_n_s8(c, 3), vdupq_n_s8(1));
        const int8x16_t v = vaddq_s8(vld1q_s8(Si + 16 * u + 1), vld1q_s8(Mi + 16 * u));
        uint8x16_t ok = vcleq_s8(v, thr);
        // eligible: c == cmax, or lo <= c < cmax
        const uint8x16_t el = vorrq_u8(vceqq_s8(c, vdupq_n_s8((int8_t)cmax)),
                                       vandq_u8(vcgeq_s8(c, vdupq_n_s8((int8_t)lo)), vcltq_s8(c, vdupq_n_s8((int8_t)cmax))));
        ok = vandq_u8(ok, el);
        const uint64_t bits = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(ok), 4)), 0);
        if (bits) {
            const int lane = (63 - __builtin_clzll(bits)) >> 2;
            const int cs = 16 * u + 2 + lane;
            return cs == cmax ? 0 : cBase - cs;
        }
    }
    return -1;
}

// F21: hamming-phase reject filter. firstHammingMatch returns stock's first pos in [start, end) whose
// countMismatchesBounded(adata + so, rdata + so + pos, cmplen - so, cmplen/8) <= cmplen/8 (cmplen = min(rlen - pos,
// alen), so = max(0, -pos)), or INT_MIN. The mismatches among the first min(16, cmplen - so) compared bytes are a
// lower bound of the full count, so a position is rejected exactly when that bound already exceeds cmplen/8; any
// other position is decided by the unchanged countMismatchesBounded call.
#define FASTP_HAM_VMAX 1024
static int firstHammingMatch(const char* rdata, int rlen, const char* adata, int alen, int start, int end) {
    if (rlen > FASTP_HAM_VMAX || alen > FASTP_HAM_VMAX || start < -16) {
        for (int pos = start; pos < end; pos++) {
            const int cmplen = std::min(rlen - pos, alen), so = std::max(0, -pos);
            if (fastp_simd::countMismatchesBounded(adata + so, rdata + so + pos, cmplen - so, cmplen / 8) <= cmplen / 8)
                return pos;
        }
        return INT_MIN;
    }
    alignas(16) uint8_t rbuf[FASTP_HAM_VMAX + 32], abuf[FASTP_HAM_VMAX + 32];
    // F23: lanes past the read or adapter are masked off by `live`, so when the bytes up to +32 lie in one page the
    // vector filter reads the caller's buffers directly instead of zero-padded copies (same lanes, same decisions).
    const uint8_t* rb = (const uint8_t*)rdata;
    const uint8_t* ab = (const uint8_t*)adata;
    if (!fastpSpanOk(rdata, rlen + 32)) {
        memcpy(rbuf, rdata, rlen);
        memset(rbuf + rlen, 0, 32);
        rb = rbuf;
    }
    if (!fastpSpanOk(adata, alen + 32)) {
        memcpy(abuf, adata, alen);
        memset(abuf + alen, 0, 32);
        ab = abuf;
    }
    static const uint8_t IOTA[16] = {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    const uint8x16_t iota = vld1q_u8(IOTA);
    const uint8x16_t a0 = vld1q_u8(ab);
    int pos = start;
    // F26: positions pos >= 0 (so = 0) are filtered 16 at a time by columns: for compared byte j, lanes l = 0..15 of
    // one block hold r[b + l + j] != a[j], live when j < min(16, cmplen(b + l)), i.e. j < alen and b + l + j < rlen.
    // The per-lane sums are the same first-16-byte mismatch counts as the per-position filter below, and positions
    // that survive are checked in increasing order by the same countMismatchesBounded call. Reads rb[b .. b + 30] for
    // b < end <= rlen, inside the rlen + 32 bytes the per-position filter may read.
    const int negEnd = std::min(end, 0);
    for (; pos < negEnd; pos++) {
        const int cmplen = std::min(rlen - pos, alen), so = std::max(0, -pos);
        const int n = cmplen - so, allowed = cmplen / 8;
        if (n > 0 && pos + so >= 0 && pos + so + 16 <= rlen + 32) {
            const uint8x16_t a = so ? vld1q_u8(ab + so) : a0;
            const uint8x16_t live = vcltq_u8(iota, vdupq_n_u8((uint8_t)std::min(n, 16)));
            const uint8x16_t ne = vbicq_u8(live, vceqq_u8(a, vld1q_u8(rb + pos + so)));
            if ((int)vaddvq_u8(vshrq_n_u8(ne, 7)) > allowed)
                continue;
        }
        if (fastp_simd::countMismatchesBounded(adata + so, rdata + so + pos, cmplen - so, allowed) <= allowed)
            return pos;
    }
    if (end <= rlen) {
        static const uint16_t IOTA16[8] = {0, 1, 2, 3, 4, 5, 6, 7};
        const uint16x8_t i16 = vld1q_u16(IOTA16);
        const int jmax = std::min(16, alen);
        for (int b = pos; b < end; b += 16) {
            uint8x16_t cnt = vdupq_n_u8(0);
            for (int j = 0; j < jmax; j++) {
                const int lim = std::max(0, std::min(16, rlen - b - j));
                const uint8x16_t live = vcltq_u8(iota, vdupq_n_u8((uint8_t)lim));
                cnt = vsubq_u8(cnt, vbicq_u8(live, vceqq_u8(vld1q_u8(rb + b + j), vdupq_n_u8(ab[j]))));
            }
            // allowed(b + l) = min(rlen - b - l, alen) / 8; lanes l >= end - b are dropped below
            const uint16x8_t x = vdupq_n_u16((uint16_t)(rlen - b)), al = vdupq_n_u16((uint16_t)alen);
            const uint16x8_t c0 = vminq_u16(vsubq_u16(x, i16), al);
            const uint16x8_t c1 = vminq_u16(vsubq_u16(x, vaddq_u16(i16, vdupq_n_u16(8))), al);
            const uint8x16_t allowedv = vcombine_u8(vmovn_u16(vshrq_n_u16(c0, 3)), vmovn_u16(vshrq_n_u16(c1, 3)));
            const int nl = std::min(16, end - b);
            const uint8x16_t ok = vandq_u8(vcleq_u8(cnt, allowedv), vcltq_u8(iota, vdupq_n_u8((uint8_t)nl)));
            uint64_t bits = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(ok), 4)), 0);
            while (bits) {
                const int l = __builtin_ctzll(bits) >> 2;
                bits &= ~(0xFULL << (4 * l));
                const int p = b + l, cmplen = std::min(rlen - p, alen), allowed = cmplen / 8;
                if (fastp_simd::countMismatchesBounded(adata, rdata + p, cmplen, allowed) <= allowed)
                    return p;
            }
        }
        return INT_MIN;
    }
    for (; pos < end; pos++) {
        const int cmplen = std::min(rlen - pos, alen), so = std::max(0, -pos);
        const int n = cmplen - so, allowed = cmplen / 8;
        if (n > 0 && pos + so >= 0 && pos + so + 16 <= rlen + 32) {
            const uint8x16_t a = so ? vld1q_u8(ab + so) : a0;
            const uint8x16_t live = vcltq_u8(iota, vdupq_n_u8((uint8_t)std::min(n, 16)));
            const uint8x16_t ne = vbicq_u8(live, vceqq_u8(a, vld1q_u8(rb + pos + so)));
            if ((int)vaddvq_u8(vshrq_n_u8(ne, 7)) > allowed)
                continue;
        }
        if (fastp_simd::countMismatchesBounded(adata + so, rdata + so + pos, cmplen - so, allowed) <= allowed)
            return pos;
    }
    return INT_MIN;
}
#define FASTP_FOGM firstOneGapMatchV
#else
#define FASTP_FOGM firstOneGapMatch
#endif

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

// F22: the match decision of trimBySequence (unchanged statements), shared by the Read and raw-text forms. Reads
// rdata[0..rlen) and adata[0..alen) only. Returns found; pos is stock's pos when found.
static bool adapterMatchPos(const char* rdata, int rlen, const char* adata, int alen, int matchReq, int& posOut) {
    const int allowOneMismatchForEach = 8;
    (void)allowOneMismatchForEach;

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
#ifdef FASTP_AT_NEON
    // F21: same first pos as the loop below (allowOneMismatchForEach == 8), with a vector reject filter
    {
        const int p = firstHammingMatch(rdata, rlen, adata, alen, start, rlen - matchReq);
        if (p != INT_MIN) { pos = p; found = true; }
    }
#else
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
#endif

    // if failed to exact match, we try one gap
    // to lower computational cost, we only allow one gap, and it's much enough for short reads
    // we try insertion in the sequence
    bool hasInsertion = false;
    if(!found) {
        // F17c: same result and pos as stock's loop over Matcher::matchWithOneInsertion(rdata, adata,
        // min(rlen - pos - 1, alen), cmplen/8 - 1) for pos < rlen - matchReq - 1 (see firstOneGapMatch)
        static_assert(sizeof(int) >= 4, "");
        const int p = FASTP_FOGM(rdata, adata, rlen - 1, alen, rlen - matchReq - 1);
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
        const int p = FASTP_FOGM(adata, rdata, rlen, alen - 1, rlen - matchReq);
        if (p >= 0) {
            pos = p;
            found = true;
            hasDeletion = true;
        }
    }

    posOut = pos;
    (void)hasInsertion; (void)hasDeletion;
    return found;
}

bool AdapterTrimmer::trimBySequence(Read* r, FilterResult* fr, string& adapterseq, bool isR2, int matchReq) {
    int rlen = r->length();
    int alen = adapterseq.length();

    const char* adata = adapterseq.c_str();
    const char* rdata = r->mSeq->c_str();

    int pos = 0;
    const bool found = adapterMatchPos(rdata, rlen, adata, alen, matchReq, pos);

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

// F22: trimBySequence for a read given as raw text whose current length is len (a prefix of seq): the same
// decision and FilterResult records; len becomes the length trimBySequence leaves the Read with.
bool AdapterTrimmer::trimBySequenceRaw(const char* seq, int& len, FilterResult* fr, string& adapterseq, bool isR2, int matchReq) {
    const int rlen = len;
    const int alen = adapterseq.length();
    int pos = 0;
    if (!adapterMatchPos(seq, rlen, adapterseq.c_str(), alen, matchReq, pos))
        return false;
    if(pos < 0) {
        string adapter = adapterseq.substr(0, alen+pos);
        len = 0;
        if(fr)
            fr->addAdapterTrimmed(adapter, isR2);
    } else {
        string adapter(seq + pos, (size_t)(rlen - pos));
        len = pos;
        if(fr)
            fr->addAdapterTrimmed(adapter, isR2);
    }
    return true;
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