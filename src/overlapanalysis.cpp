#include <stdint.h>
#include <string.h>
#include <vector>
#include "matcher.h"
#include "overlapanalysis.h"
#include "simd.h"
#if defined(__aarch64__)
#include <arm_neon.h>
#elif defined(__SSE2__)
#include <emmintrin.h>
#endif

// candidate: mismatches among the first 16 bases. It is a lower bound of the bounded count that
// acceptNoGapOverlap() computes over min(len, 50) >= 16 bases, so an offset with more than `limit`
// mismatches here is rejected exactly as before, without the dispatched call. Offsets that pass go
// through the unchanged check.
static inline int fastp_mismatches16(const char* a, const char* b) {
#if defined(__aarch64__)
    uint8x16_t eq = vceqq_u8(vld1q_u8((const uint8_t*)a), vld1q_u8((const uint8_t*)b));
    return 16 - (int)vaddvq_u8(vshrq_n_u8(eq, 7));
#elif defined(__SSE2__)
    __m128i eq = _mm_cmpeq_epi8(_mm_loadu_si128((const __m128i*)a), _mm_loadu_si128((const __m128i*)b));
    return 16 - __builtin_popcount((unsigned)_mm_movemask_epi8(eq));
#else
    int d = 0;
    for (int i = 0; i < 16; i++) d += a[i] != b[i];
    return d;
#endif
}


#if defined(__aarch64__)
// O1: lane k = number of j in [0,16) with a[k + j] != b[j], i.e. fastp_mismatches16(a + k, b) for 16
// consecutive offsets at once (bd[j] holds b[j] in every lane). The caller pads `a` so the loads stay in
// bounds; lanes whose window would leave the real sequence are never used.
static inline uint8x16_t fastp_mism16x16(const uint8_t* a, const uint8x16_t* bd) {
    uint8x16_t cnt = vdupq_n_u8(0);
    for (int j = 0; j < 16; j++)
        cnt = vsubq_u8(cnt, vceqq_u8(vld1q_u8(a + j), bd[j]));
    return vsubq_u8(vdupq_n_u8(16), cnt);
}
#endif

#if defined(__aarch64__)
// F1: fastp_simd::reverseComplement() for the 16-lane NEON target, with the same two mappings in the same
// places: whole 16-byte blocks from the start of src map by the low nibble of each byte (table below),
// and the remaining len % 16 bytes map by the switch of the scalar tail (A/a->T, T/t->A, C/c->G, G/g->C,
// anything else->N), here as a 256-entry table instead of a branch per base.
static uint8_t f1RcTail[256];
static inline void f1ReverseComplement16(const char* src, char* dst, int len) {
    static const uint8_t kComplement[16] = {
        'N', 'T', 'N', 'G', 'A', 'N', 'N', 'C',
        'N', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
    };
    const uint8x16_t table = vld1q_u8(kComplement);
    const uint8x16_t mask = vdupq_n_u8(0x0F);
    int i = 0;
    for (; i + 16 <= len; i += 16) {
        const uint8x16_t comp = vqtbl1q_u8(table, vandq_u8(vld1q_u8((const uint8_t*)src + i), mask));
        const uint8x16_t r = vrev64q_u8(comp);
        vst1q_u8((uint8_t*)dst + len - i - 16, vextq_u8(r, r, 8));
    }
    for (; i < len; i++)
        dst[len - 1 - i] = (char)f1RcTail[(uint8_t)src[i]];
}
// The dispatched kernel is used unless it is observed to have exactly this 16-lane block/tail split: for
// every length 0..96 and every byte value, both kernels must give the same output (a kernel with another
// vector width maps a different set of positions by the low nibble, which e.g. byte 'D' exposes).
static bool f1RcInit() {
    for (int c = 0; c < 256; c++) f1RcTail[c] = 'N';
    f1RcTail['A'] = f1RcTail['a'] = 'T'; f1RcTail['T'] = f1RcTail['t'] = 'A';
    f1RcTail['C'] = f1RcTail['c'] = 'G'; f1RcTail['G'] = f1RcTail['g'] = 'C';
    if (getenv("FASTP_DISABLE_F1_RC")) return false;
    char in[96], a[96], b[96];
    for (int c = 0; c < 256; c++) {
        for (int len = 0; len <= 96; len++) {
            for (int i = 0; i < len; i++) in[i] = (char)((i % 7 == 3) ? (c * 31 + i * 17) & 0xFF : c);
            fastp_simd::reverseComplement(in, a, len);
            f1ReverseComplement16(in, b, len);
            if (memcmp(a, b, len) != 0) return false;
        }
    }
    return true;
}
static const bool f1RcOk = f1RcInit();
#endif

OverlapAnalysis::OverlapAnalysis(){
}


OverlapAnalysis::~OverlapAnalysis(){
}

OverlapResult OverlapAnalysis::analyze(Read* r1, Read* r2, int overlapDiffLimit, int overlapRequire, double diffPercentLimit, bool allowGap) {
    return analyze(r1->mSeq, r2->mSeq, overlapDiffLimit, overlapRequire, diffPercentLimit, allowGap);
}

// ported from the python code of AfterQC
OverlapResult OverlapAnalysis::analyze(string*  r1, string*  r2, int diffLimit, int overlapRequire, double diffPercentLimit, bool allowGap) {
    return analyzeRaw(r1->c_str(), (int)r1->length(), r2->c_str(), (int)r2->length(), diffLimit, overlapRequire, diffPercentLimit, allowGap);
}

// F1: the unchanged body of analyze() on the sequences' bytes and lengths. With allowGap == false it
// never reads seq1[len1] or seq2[len2] or beyond, so the bytes need not be NUL-terminated; the gap
// branches are only reached through the string overload above, with the same c_str() bytes as before.
OverlapResult OverlapAnalysis::analyzeRaw(const char* seq1, int len1, const char* seq2, int len2, int diffLimit, int overlapRequire, double diffPercentLimit, bool allowGap) {
    // Reuse thread_local buffer to avoid per-call allocation
    thread_local string rcr2;
    rcr2.resize(len2);
#if defined(__aarch64__)
    if (f1RcOk) f1ReverseComplement16(seq2, &rcr2[0], len2);
    else
#endif
    fastp_simd::reverseComplement(seq2, &rcr2[0], len2);
    // use the pointer directly for speed
    const char* str1 = seq1;
    const char* str2 = rcr2.c_str();

    int complete_compare_require = 50;

    int overlap_len = 0;
    int offset = 0;
    int diff = 0;

    auto acceptNoGapOverlap = [&](const char* a, const char* b, int len, int overlapDiffLimit, int& mismatchCount) {
        const int protectedPrefix = min(len, complete_compare_require);
        mismatchCount = fastp_simd::countMismatchesBounded(a, b, protectedPrefix, overlapDiffLimit);
        if (mismatchCount > overlapDiffLimit) {
            return false;
        }
        if (len > complete_compare_require) {
            mismatchCount = fastp_simd::countMismatches(a, b, len);
        }
        return true;
    };

#if defined(__aarch64__)
    // O1: when every offset of both no-gap loops has overlap_len >= 16, compute the 16-base prefilter for
    // 16 offsets per pass. Offsets are still visited in the original order, the same offsets are skipped
    // (prefilter count > overlapDiffLimit), and every other offset goes through the unchanged
    // acceptNoGapOverlap(), so the result is identical.
    const bool o1 = overlapRequire >= 16 && len1 >= 16 && len2 >= 16;
#else
    const bool o1 = false;
#endif
#if defined(__aarch64__)
    if (o1) {
        thread_local std::vector<uint8_t> pad;
        const int padLen = max(len1, len2) + 48;
        if ((int)pad.size() < padLen) pad.resize(padLen);
        uint8x16_t bd[16];
        // forward with no gap: offset in [0, len1 - overlapRequire), window str1 + offset vs str2
        memcpy(pad.data(), str1, len1);
        memset(pad.data() + len1, 0, 48);
        for (int j = 0; j < 16; j++) bd[j] = vdupq_n_u8((uint8_t)str2[j]);
        const int endF = len1 - overlapRequire;
        for (int base = 0; base < endF; base += 16) {
            const uint8x16_t mv = fastp_mism16x16(pad.data() + base, bd);
            if ((int)vminvq_u8(mv) > diffLimit) continue;   // every lane > diffLimit >= overlapDiffLimit
            uint8_t m[16];
            vst1q_u8(m, mv);
            const int lim = min(16, endF - base);
            for (int k = 0; k < lim; k++) {
                const int o = base + k;
                overlap_len = min(len1 - o, len2);
                int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));
                if (overlap_len >= 16 && (int)m[k] > overlapDiffLimit)
                    continue;
                if (acceptNoGapOverlap(str1 + o, str2, overlap_len, overlapDiffLimit, diff)) {
                    OverlapResult ov;
                    ov.overlapped = true;
                    ov.offset = o;
                    ov.overlap_len = overlap_len;
                    ov.diff = diff;
                    ov.hasGap = false;
                    return ov;
                }
            }
        }
        // reverse with no gap: offset = -t, t in [0, len2 - overlapRequire), window str1 vs str2 + t
        memcpy(pad.data(), str2, len2);
        memset(pad.data() + len2, 0, 48);
        for (int j = 0; j < 16; j++) bd[j] = vdupq_n_u8((uint8_t)str1[j]);
        const int endR = len2 - overlapRequire;
        for (int base = 0; base < endR; base += 16) {
            const uint8x16_t mv = fastp_mism16x16(pad.data() + base, bd);
            if ((int)vminvq_u8(mv) > diffLimit) continue;
            uint8_t m[16];
            vst1q_u8(m, mv);
            const int lim = min(16, endR - base);
            for (int k = 0; k < lim; k++) {
                const int t = base + k;
                overlap_len = min(len1, len2 - t);
                int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));
                if (overlap_len >= 16 && (int)m[k] > overlapDiffLimit)
                    continue;
                if (acceptNoGapOverlap(str1, str2 + t, overlap_len, overlapDiffLimit, diff)) {
                    OverlapResult ov;
                    ov.overlapped = true;
                    ov.offset = -t;
                    ov.overlap_len = overlap_len;
                    ov.diff = diff;
                    ov.hasGap = false;
                    return ov;
                }
            }
        }
    }
#endif

    // forward with no gap
    // a match of less than overlapRequire is considered as unconfident
    while (!o1 && offset < len1-overlapRequire) {
        // the overlap length of r1 & r2 when r2 is move right for offset
        overlap_len = min(len1 - offset, len2);
        int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));

        if (overlap_len >= 16 && fastp_mismatches16(str1 + offset, str2) > overlapDiffLimit) {
            offset += 1;
            continue;
        }
        if (acceptNoGapOverlap(str1 + offset, str2, overlap_len, overlapDiffLimit, diff)) {
            OverlapResult ov;
            ov.overlapped = true;
            ov.offset = offset;
            ov.overlap_len = overlap_len;
            ov.diff = diff;
            ov.hasGap = false;
            return ov;
        }

        offset += 1;
    }


    // reverse with no gap
    // in this case, the adapter is sequenced since TEMPLATE_LEN < SEQ_LEN
    // check if distance can get smaller if offset goes negative
    // this only happens when insert DNA is shorter than sequencing read length, and some adapter/primer is sequenced but not trimmed cleanly
    // we go reversely
    offset = 0;
    while (!o1 && offset > -(len2-overlapRequire)){
        // the overlap length of r1 & r2 when r2 is move right for offset
        overlap_len = min(len1,  len2- abs(offset));
        int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));

        if (overlap_len >= 16 && fastp_mismatches16(str1, str2 + (-offset)) > overlapDiffLimit) {
            offset -= 1;
            continue;
        }
        if (acceptNoGapOverlap(str1, str2 + (-offset), overlap_len, overlapDiffLimit, diff)) {
            OverlapResult ov;
            ov.overlapped = true;
            ov.offset = offset;
            ov.overlap_len = overlap_len;
            ov.diff = diff;
            ov.hasGap = false;
            return ov;
        }

        offset -= 1;
    }

    if(allowGap) {
        // forward with one gap
        offset = 0;
        while (offset < len1-overlapRequire) {
            // the overlap length of r1 & r2 when r2 is move right for offset
            overlap_len = min(len1 - offset, len2);
            int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));

            int diff = Matcher::diffWithOneInsertion(str1 + offset, str2, overlap_len-1, overlapDiffLimit);
            if(diff <0 || diff > overlapDiffLimit)
                diff = Matcher::diffWithOneInsertion(str2, str1 + offset, overlap_len-1, overlapDiffLimit);
            
            if (diff <= overlapDiffLimit && diff >=0){
                OverlapResult ov;
                ov.overlapped = true;
                ov.offset = offset;
                ov.overlap_len = overlap_len;
                ov.diff = diff;
                ov.hasGap = true;
                return ov;
            }

            offset += 1;
        }

        // reverse with one gap
        offset = 0;
        while (offset > -(len2-overlapRequire)){
            // the overlap length of r1 & r2 when r2 is move right for offset
            overlap_len = min(len1,  len2- abs(offset));
            int overlapDiffLimit = min(diffLimit, (int)(overlap_len * diffPercentLimit));

            int diff = Matcher::diffWithOneInsertion(str1, str2-offset, overlap_len-1, overlapDiffLimit);
            if(diff <0 || diff > overlapDiffLimit)
                diff = Matcher::diffWithOneInsertion(str2-offset, str1, overlap_len-1, overlapDiffLimit);
            
            if (diff <= overlapDiffLimit && diff >=0){
                OverlapResult ov;
                ov.overlapped = true;
                ov.offset = offset;
                ov.overlap_len = overlap_len;
                ov.diff = diff;
                ov.hasGap = true;
                return ov;
            }

            offset -= 1;
        }
    }

    OverlapResult ov;
    ov.overlapped = false;
    ov.offset = ov.overlap_len = ov.diff = 0;
    ov.hasGap = false;
    return ov;
}

Read* OverlapAnalysis::merge(Read* r1, Read* r2, OverlapResult ov) {
    int ol = ov.overlap_len;
    if(!ov.overlapped)
        return NULL;

    int len1 = ol + max(0, ov.offset);
    int len2 = 0; 
    if(ov.offset > 0)
        len2 = r2->length() - ol;

    Read* rr2 = r2->reverseComplement();
    string mergedSeq = r1->mSeq->substr(0, len1);
    if(ov.offset > 0) {
        mergedSeq += rr2->mSeq->substr(ol, len2);
    }

    string mergedQual = r1->mQuality->substr(0, len1);
    if(ov.offset > 0) {
        mergedQual += rr2->mQuality->substr(ol, len2);
    }

    delete rr2;

    string name = *(r1->mName) + " merged_" + to_string(len1) + "_" + to_string(len2);
    string strand = *(r1->mStrand);
    if (strand != "+") {
      strand = strand + " merged_" + to_string(len1) + "_" + to_string(len2);
    }
    Read* mergedRead = new Read(new string(name), new string(mergedSeq), new string(strand), new string(mergedQual));

    return mergedRead;
}

bool OverlapAnalysis::test(){
    //Sequence r1("CAGCGCCTACGGGCCCCTTTTTCTGCGCGACCGCGTGGCTGTGGGCGCGGATGCCTTTGAGCGCGGTGACTTCTCACTGCGTATCGAGCCGCTGGAGGTCTCCC");
    //Sequence r2("ACCTCCAGCGGCTCGATACGCAGTGAGAAGTCACCGCGCTCAAAGGCATCCGCGCCCACAGCCACGCGGTCGCGCAGAAAAAGGGGCCCGTAGGCGCGGCTCCC");

    string* r1 = new string("CAGCGCCTACGGGCCCCTTTTTCTGCGCGACCGCGTGGCTGTGGGCGCGGATGCCTTTGAGCGCGGTGACTTCTCACTGCGTATCGAGC");
    string* r2 = new string("ACCTCCAGCGGCTCGATACGCAGTGAGAAGTCACCGCGCTCAAAGGCATCCGCGCCCACAGCCACGCGGTCGCGCAGAAAAAGGGGTCC");
    string* qual1 = new string("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF");
    string* qual2 = new string("#########################################################################################");
    
    OverlapResult ov = OverlapAnalysis::analyze(r1, r2, 2, 30, 0.2);

    Read read1(new string("name1"), r1, new string("+"), qual1);
    Read read2(new string("name2"), r2, new string("+"), qual2);

    Read* mergedRead = OverlapAnalysis::merge(&read1, &read2, ov);
    mergedRead->print();

    bool basic = ov.overlapped && ov.offset == 10 && ov.overlap_len == 79 && ov.diff == 1;

    string lateMismatchR1 = string(50, 'A') + string(30, 'C');
    string lateMismatchRcr2 = string(50, 'A') + string(30, 'G');
    string lateMismatchR2 = Sequence::reverseComplement(&lateMismatchRcr2);
    OverlapResult lateMismatchOv = OverlapAnalysis::analyze(&lateMismatchR1, &lateMismatchR2, 0, 30, 0.0);

    return basic
        && lateMismatchOv.overlapped
        && lateMismatchOv.offset == 0
        && lateMismatchOv.overlap_len == 80
        && lateMismatchOv.diff == 30;
}
