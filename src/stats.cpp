#include "stats.h"
#include <memory.h>
#include <sstream>
#include "util.h"
#include <limits.h>

// T2: exact batched statistics; the code and its explanation are above foldQualHist().
#if defined(__aarch64__) && defined(__ARM_NEON) && !defined(FASTP_T2_DISABLE)
#define FASTP_T2 1
#include <arm_neon.h>
#endif

#define KMER_LEN 5

Stats::Stats(Options* opt, bool isRead2, int guessedCycles, int bufferMargin){
    mOptions = opt;
    mIsRead2 = isRead2;
    mReads = 0;
    mLengthSum = 0;

    mEvaluatedSeqLen = mOptions->seqLen1;
    if(mIsRead2)
        mEvaluatedSeqLen = mOptions->seqLen2;

    if(guessedCycles == 0) {
        guessedCycles = mEvaluatedSeqLen;
    }

    mCycles = guessedCycles;
    mBases = 0;
    mQ20Total = 0;
    mQ30Total = 0;
    mQ40Total = 0;
    mQ20Summarized = 0;
    mQ30Summarized = 0;
    summarized = false;
    mKmerMin = 0;
    mKmerMax = 0;

    // extend the buffer to make sure it's long enough
    mBufLen = guessedCycles + bufferMargin;

    for(int i=0; i<8; i++){
        mBaseContents[i] = 0;
    }

    // Single allocation for the retained cycle arrays and derived totals.
    mCycleBuffer = new long[(long)CYCLE_ARRAY_COUNT * mBufLen];
    memset(mCycleBuffer, 0, sizeof(long) * CYCLE_ARRAY_COUNT * mBufLen);
    setCyclePointers(mBufLen);
    mCycleStage = new uint64_t[8 * (long)mBufLen];
    memset(mCycleStage, 0, sizeof(uint64_t) * 8 * mBufLen);
    mStageReads = 0;

    mKmerBufLen = 2<<(KMER_LEN * 2);
    mKmer = new long[mKmerBufLen];
    memset(mKmer, 0, sizeof(long)*mKmerBufLen);

    memset(mBaseQualHistogram, 0, sizeof(long)*128);
    memset(mQualHistSplit, 0, sizeof(mQualHistSplit));

    mT2Seq = NULL;
    mLastSeq = NULL;
    mLastQual = NULL;
    mT2Qual = NULL;
    mT2Len = NULL;
    mT2Rows = 0;
    mT2RowCap = 0;
    mT2Cap = 0;
    mT2Stride = 0;
    mT2MaxLen = 0;
    mT2MinLen = INT_MAX;
    mT2Bases = 0;
    mT2TailPad = 0;
    mT2K6 = NULL;
    mT2K6Pending = 0;
    mT2Other = NULL;
    mT2Others = 0;
    mT2QN = 0;
    mT2QWin = false;
    mT2QLo = 0;
    mT2Q2 = NULL;
    mT2Q2Pending = 0;
    memset(mT2QSeen, 0, sizeof(mT2QSeen));

    initOverRepSeq();
}

void Stats::setCyclePointers(int bufLen) {
    for(int i=0; i<8; i++){
        mCycleBaseContents[i]= mCycleBuffer + i * (long)bufLen;
        mCycleBaseQual[i]    = mCycleBuffer + (8 + i) * (long)bufLen;
    }
    mCycleTotalBase = mCycleBuffer + 16 * (long)bufLen;
    mCycleTotalQual = mCycleBuffer + 17 * (long)bufLen;
}

void Stats::extendBuffer(int newBufLen){
    if(newBufLen <= mBufLen)
        return ;
    foldQualHist();   // empties the staging cells before they are re-laid out
    delete[] mCycleStage;
    mCycleStage = new uint64_t[8 * (long)newBufLen];
    memset(mCycleStage, 0, sizeof(uint64_t) * 8 * newBufLen);

    long* newBuffer = new long[(long)CYCLE_ARRAY_COUNT * newBufLen];
    memset(newBuffer, 0, sizeof(long) * CYCLE_ARRAY_COUNT * newBufLen);

    // Copy each retained array into its new position.
    for(int a=0; a<CYCLE_ARRAY_COUNT; a++){
        memcpy(newBuffer + a * (long)newBufLen,
               mCycleBuffer + a * (long)mBufLen,
               sizeof(long) * mBufLen);
    }

    delete[] mCycleBuffer;
    mCycleBuffer = newBuffer;
    setCyclePointers(newBufLen);
    mBufLen = newBufLen;
}

Stats::~Stats() {
    delete[] mCycleBuffer;
    mCycleBuffer = NULL;
    delete[] mCycleStage;
    mCycleStage = NULL;
    delete[] mT2Seq;
    delete[] mT2Qual;
    delete[] mT2Len;
    delete[] mT2Other;
    delete[] mT2K6;
    delete[] mT2Q2;

    // delete memory of curves
    map<string, double*>::iterator iter;
    for(iter = mQualityCurves.begin(); iter != mQualityCurves.end(); iter++) {
        delete iter->second;
    }
    for(iter = mContentCurves.begin(); iter != mContentCurves.end(); iter++) {
        delete iter->second;
    }
    delete mKmer;

    deleteOverRepSeqDist();
}

// ---------------------------------------------------------------------------------------------
// T2: exact batched statistics (NEON builds). Without NEON, or with -DFASTP_T2_DISABLE, every
// read takes the unchanged E1 loop in statRead.
//
// What statRead has to produce for a read (all plain integer sums, so the order of the additions
// is free):
//   mCycleBaseContents[base & 7][i] += 1
//   mCycleBaseQual[base & 7][i]     += (int)(char)qual - 33
//   mBaseQualHistogram[(char)qual]  += 1   (through mQualHistSplit; a negative char lands on
//                                           entry (unsigned char)qual & 127, see stats.h)
//   mKmer[id] += 1 for every i >= 4 whose bases i-4..i are all in "ATCG" (id = 2 bits per base)
//
// The batch gets the same sums this way:
//   * cycle counts and quality sums: for 16 cycles at a time, a loop over the batch rows keeps
//     8-bit counts and 16-bit sums of (qual ^ T2_QXOR) in registers for the buckets 1, 3 and 4
//     (A, C, T; also any other byte with the same low three bits, exactly like base & 7), plus
//     the 16-bit sum over all rows. At most 255 rows of at most 255 keep both inside their lanes.
//     Bucket 7 (G) gets the rows and the sum that are left over. That is right for rows whose
//     bytes are all in buckets 1, 3, 4, 7; a row with any byte that is not A, T, C or G is
//     flagged when it is inserted, and t2Flush moves its other bytes from bucket 7 to their own
//     bucket one by one.
//   * row padding is the byte 0x01 (bucket 1) with quality T2_QXOR (adds 0 to every sum); the
//     number of padded rows per cycle is subtracted from the bucket 1 count.
//   * quality histogram: counts of up to eight known byte values by vector compare. The counts
//     are used only if they add up to the number of bases in the batch, which proves that no
//     other value occurred. Data with more values inside a 64-wide window is counted two
//     neighbouring bytes per increment (t2QualPairs), and a batch with a byte outside the window
//     is taken out again exactly. Everything else is counted byte by byte.
//   * 5-mers: a read made of A, T, C and G alone has a valid 5-mer at every position from 4 on.
//     Its bases are packed to two bits each and consecutive 5-mers are counted T2_GROUP at a time
//     as one increment of a wider cell; t2FoldKmer adds each cell to the 5-mers it stands for.
//     A read with any other byte is counted with E1's loop, unchanged.
// Bytes >= 128 in the quality string: where char is signed (macOS, x86 Linux) E1 counts them at
// histogram entry (byte & 127) and adds (byte - 256 - 33) to the quality sum; T2 does the same.
// Where char is unsigned E1 writes outside its histogram for such bytes; T2 then uses entry
// (byte & 127) and adds (byte - 33). For bytes below 128 there is one behaviour everywhere.
// ---------------------------------------------------------------------------------------------
#ifdef FASTP_T2

#ifndef T2_MAXLEN
#define T2_MAXLEN 1024          // longer reads take the E1 loop
#endif
#ifndef T2_BATCH_BYTES
#define T2_BATCH_BYTES (32 * 1024)   // both row buffers together; 91 rows of 150 bases
#endif
#ifndef T2_MAXROWS
#define T2_MAXROWS 254
#endif
#ifndef T2_K6_FOLD
#define T2_K6_FOLD (1ull << 31)  // tests build with a tiny value to exercise the fold
#endif
#if T2_MAXROWS > 255 || T2_MAXROWS < 1 || T2_MAXLEN > 4080 || T2_MAXLEN < 16
#error "T2 limits: 8-bit lanes need at most 255 rows and at most 255 vectors per row"
#endif
#ifndef T2_KW
#define T2_KW 6                  // bases per staged cell: 6 (two 5-mers) or 7 (three)
#endif
#define T2_GROUP (T2_KW - 4)
#define T2_SINGLE (1u << (2 * T2_KW))
#define T2_K6_SIZE (T2_SINGLE + 1024)
#if CHAR_MIN < 0
#define T2_QXOR 0x80             // (qual ^ 0x80) == (int)(char)qual + 128
#define T2_QBIAS 161             // 128 + 33
#else
#define T2_QXOR 0x00
#define T2_QBIAS 33
#endif
#define T2_PADBASE 0x01

static inline int t2Round16(int n) { return (n + 15) & ~15; }

void Stats::t2Alloc(int cap) {
    delete[] mT2Seq;
    delete[] mT2Qual;
    delete[] mT2Len;
    delete[] mT2Other;
    mT2Cap = cap;
    mT2Stride = cap + 16;
    int rows = T2_BATCH_BYTES / (2 * mT2Stride);
    if(rows < 16) rows = 16;
    if(rows > T2_MAXROWS) rows = T2_MAXROWS;
    mT2RowCap = rows;
    mT2Seq = new uint8_t[(size_t)rows * mT2Stride];
    mT2Qual = new uint8_t[(size_t)rows * mT2Stride];
    mT2Len = new int[rows];
    mT2Other = new int[rows];
    if(!mT2K6) {
        mT2K6 = new uint32_t[T2_K6_SIZE];
        memset(mT2K6, 0, sizeof(uint32_t) * T2_K6_SIZE);
    }
}

// 5-mer staging. One staging increment stands for T2_GROUP consecutive 5-mers: the T2_KW bases they
// span, two bits each, are the cell index. The index has the EARLIEST base in the lowest bits (the
// order in which bases come out of a vector), so t2FoldKmer converts each staged 5-mer to fastp's
// index (earliest base in the highest bits) with t2Rev5.
//   cells 0 .. 4^T2_KW - 1         : T2_GROUP 5-mers in a row
//   cells 4^T2_KW .. 4^T2_KW + 1023 : one 5-mer (the last one or two of a read)
// Only reads made of A, T, C and G alone are staged; any other read is counted with E1's loop.
static inline unsigned t2Rev5(unsigned r) {
    return ((r & 3) << 8) | (((r >> 2) & 3) << 6) | (((r >> 4) & 3) << 4) | (((r >> 6) & 3) << 2) | ((r >> 8) & 3);
}

void Stats::t2FoldKmer() {
    if(!mT2K6Pending)
        return;
    uint32_t* k6 = mT2K6;
    for(unsigned y = 0; y < T2_SINGLE; y++) {
        const uint32_t n = k6[y];
        if(n) {
            for(int t = 0; t < T2_GROUP; t++)
                mKmer[t2Rev5((y >> (2 * t)) & 0x3FF)] += n;
            k6[y] = 0;
        }
    }
    for(unsigned y = 0; y < 1024; y++) {
        mKmer[t2Rev5(y)] += k6[T2_SINGLE + y];
        k6[T2_SINGLE + y] = 0;
    }
    mT2K6Pending = 0;
}

// 16 bases -> 64 bits, one nibble per base: 4 | value for A,T,C,G (value 0,1,2,3) and 0 for every
// other byte. The table is indexed by (byte ^ 0x40); an index above 31 reads as 0, so only the four
// exact bytes get a non-zero nibble. Each table byte holds its nibble twice so that one narrowing
// shift packs the vector.
static const uint8_t T2_NIB[32] = {
    0, 0x44/*A*/, 0, 0x66/*C*/, 0, 0, 0, 0x77/*G*/, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0x55/*T*/, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
static inline uint64_t t2Nibbles(uint8x16_t c, uint8x16x2_t tab) {
    const uint8x16_t t = vqtbl2q_u8(tab, veorq_u8(c, vdupq_n_u8(0x40)));
    return vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(t), 4)), 0);
}
// keeps bits 0-1 of every nibble: 16 nibbles -> 32 bits, base i at bits 2i
static inline uint32_t t2Pack(uint64_t x) {
    x &= 0x3333333333333333ull;
    x = (x | (x >> 2)) & 0x0F0F0F0F0F0F0F0Full;
    x = (x | (x >> 4)) & 0x00FF00FF00FF00FFull;
    x = (x | (x >> 8)) & 0x0000FFFF0000FFFFull;
    x = (x | (x >> 16)) & 0xFFFFFFFFull;
    return (uint32_t)x;
}
#define T2_VALID 0x4444444444444444ull

// Copies one read into its row, pads the row to a multiple of 16 and writes the 2-bit values of
// its bases to codes (base i at bits 2i of the little-endian stream). Returns true when every
// base is A, T, C or G.
static inline bool t2CopyCodes(uint8_t* s, uint8_t* q, const char* seq, const char* qual, int len, uint32_t* codes) {
    const uint8x16x2_t tab = {{vld1q_u8(T2_NIB), vld1q_u8(T2_NIB + 16)}};
    const int full = len >> 4;
    uint64_t all = T2_VALID;
    for(int v = 0; v < full; v++) {
        const uint8x16_t c = vld1q_u8((const uint8_t*)seq + 16 * v);
        vst1q_u8(s + 16 * v, c);
        vst1q_u8(q + 16 * v, vld1q_u8((const uint8_t*)qual + 16 * v));
        const uint64_t cur = t2Nibbles(c, tab);
        all &= cur;
        codes[v] = t2Pack(cur);
    }
    const int rest = len & 15;
    if(rest) {
        uint64_t cur;
        if(full) {
            // the read's last 16 bytes overlap the vectors already copied; the padding goes behind
            // them (a row has 16 spare bytes after its capacity)
            const uint8x16_t c = vld1q_u8((const uint8_t*)seq + len - 16);
            vst1q_u8(s + len - 16, c);
            vst1q_u8(q + len - 16, vld1q_u8((const uint8_t*)qual + len - 16));
            vst1q_u8(s + len, vdupq_n_u8(T2_PADBASE));
            vst1q_u8(q + len, vdupq_n_u8(T2_QXOR));
            cur = t2Nibbles(c, tab) >> (4 * (16 - rest));   // the nibbles of the last `rest` bases
        } else {
            vst1q_u8(s, vdupq_n_u8(T2_PADBASE));
            vst1q_u8(q, vdupq_n_u8(T2_QXOR));
            memcpy(s, seq, rest);
            memcpy(q, qual, rest);
            cur = t2Nibbles(vld1q_u8(s), tab);
        }
        all &= cur | (~0ull << (4 * rest));   // only the read's own bases count
        codes[full] = t2Pack(cur);
    }
    return all == T2_VALID;
}

// 5-mers of a read made of A, T, C and G alone: len - 4 of them, staged T2_GROUP at a time. The
// values stay in a register (buf, earliest base lowest); loading them back as wider words would
// wait for the 32-bit stores of t2CopyCodes.
static inline void t2KmerClean(uint32_t* k6, const uint32_t* codes, int len) {
#if T2_KW == 6
    // Straight-line form for pairs: position pair (2k, 2k+1) of a vector needs the six bases that
    // end at 2k+1, so with the previous vector's last four bases in the low byte of comb the cell
    // of pair k is 12 bits at bit 4k.
    const int full = len >> 4;
    if(full > 0) {
        const int rest = len & 15;
        uint64_t comb = codes[0];
        // the first vector has no 5-mer ending before position 4: pairs (4,5) .. (14,15)
        k6[comb & 0xFFF]++;         k6[(comb >> 4) & 0xFFF]++;
        k6[(comb >> 8) & 0xFFF]++;  k6[(comb >> 12) & 0xFFF]++;
        k6[(comb >> 16) & 0xFFF]++; k6[comb >> 20]++;
        uint64_t carry = comb >> 24;
        for(int v = 1; v < full; v++) {
            comb = carry | ((uint64_t)codes[v] << 8);
            k6[comb & 0xFFF]++;         k6[(comb >> 4) & 0xFFF]++;
            k6[(comb >> 8) & 0xFFF]++;  k6[(comb >> 12) & 0xFFF]++;
            k6[(comb >> 16) & 0xFFF]++; k6[(comb >> 20) & 0xFFF]++;
            k6[(comb >> 24) & 0xFFF]++; k6[(comb >> 28) & 0xFFF]++;
            carry = comb >> 32;
        }
        if(rest) {
            comb = carry | ((uint64_t)codes[full] << 8);
            for(int k = 0; k < (rest >> 1); k++)
                k6[(comb >> (4 * k)) & 0xFFF]++;
            if(rest & 1)   // the last position has no partner
                k6[T2_SINGLE + ((comb >> (2 * (rest - 1))) & 0x3FF)]++;
        }
        return;
    }
#endif
    uint64_t buf = 0;
    int have = 0;   // bases in buf, at most T2_KW - 1 between vectors
    const int nvec = (len + 15) >> 4;
    for(int v = 0; v < nvec; v++) {
        buf |= (uint64_t)codes[v] << (2 * have);
        have += (v == nvec - 1) ? len - 16 * v : 16;
        while(have >= T2_KW) {
            k6[buf & (T2_SINGLE - 1)]++;
            buf >>= 2 * T2_GROUP;
            have -= T2_GROUP;
        }
    }
    while(have >= 5) {   // fewer than T2_GROUP 5-mers are left
        k6[T2_SINGLE + (buf & 0x3FF)]++;
        buf >>= 2;
        have--;
    }
}

inline void Stats::t2Insert(const char* seq, const char* qual, int len) {
    if(len > mT2Cap) {
        t2Flush();
        int cap = t2Round16(max(len, mT2Cap + mT2Cap / 4));
        t2Alloc(min(cap, t2Round16(T2_MAXLEN)));
    }
    const int row = mT2Rows;
    uint32_t codes[T2_MAXLEN / 16 + 1];
    if(t2CopyCodes(mT2Seq + (size_t)row * mT2Stride, mT2Qual + (size_t)row * mT2Stride, seq, qual, len, codes)) {
        if(len > 4) {
            t2KmerClean(mT2K6, codes, len);
            mT2K6Pending += (uint64_t)(len - 4);
        }
    } else {
        // E1's loop for the 5-mers, and the row is remembered for the bucket correction in t2Flush
        mT2Other[mT2Others++] = row;
        int run = 0;
        unsigned kmer = 0;
        for(int i = 0; i < len; i++) {
            int val = base2val(seq[i]);
            run = val < 0 ? 0 : run + 1;
            kmer = ((kmer << 2) | (unsigned)(val & 3)) & 0x3FF;
            if(run >= 5)
                mKmer[kmer]++;
        }
    }
    mT2Len[row] = len;
    mLastSeq = (const char*)(mT2Seq + (size_t)row * mT2Stride);
    mLastQual = (const char*)(mT2Qual + (size_t)row * mT2Stride);
    if(len > mT2MaxLen) mT2MaxLen = len;
    if(len < mT2MinLen) mT2MinLen = len;
    mT2Bases += len;
    mT2TailPad += t2Round16(len) - len;
    if(++mT2Rows == mT2RowCap)
        t2Flush();
    if(mT2K6Pending >= T2_K6_FOLD)
        t2FoldKmer();
}

// Vector quality histogram of the batch for KK listed byte values (unused slots repeat value 0 of
// the list and are not read back). counts[k] includes padding bytes equal to vals[k].
template<int KK>
static inline void t2QualCounts(const uint8_t* qual, int stride, const int* lens, int rows,
                                const uint8_t* vals, long* counts) {
    uint8x16_t val[KK];
    for(int k = 0; k < KK; k++)
        val[k] = vdupq_n_u8(vals[k]);
    for(int r = 0; r < rows; r++) {
        const uint8_t* q = qual + (size_t)r * stride;
        const int nvec = (lens[r] + 15) >> 4;   // <= 255, so the 8-bit lanes cannot wrap
        uint8x16_t acc[KK];
        for(int k = 0; k < KK; k++)
            acc[k] = vdupq_n_u8(0);
        for(int v = 0; v < nvec; v++) {
            const uint8x16_t x = vld1q_u8(q + 16 * v);
            for(int k = 0; k < KK; k++)
                acc[k] = vsubq_u8(acc[k], vceqq_u8(x, val[k]));
        }
        for(int k = 0; k < KK; k++)
            counts[k] += vaddlvq_u8(acc[k]);
    }
}

// Window quality histogram: for data with more than eight quality values that all lie in
// [lo, lo + 63]. Two neighbouring bytes of a full vector are one increment of the pair cell
// (x0 & 63) | (x1 & 63) << 6 with x = byte - lo; the bytes after a row's last full vector go to
// the per-byte cells 4096 + byte. There are four such tables (T2_Q2_TABLE cells each). Returns the largest x seen: above 63 means some byte was outside
// the window, and the caller then removes this batch again with sign = -1 (the same cells, so the
// removal is exact) and counts it byte by byte.
#define T2_Q2_TABLE (4096 + 256)
static inline unsigned t2QualPairs(uint32_t* q2, const uint8_t* qual, int stride, const int* lens, int rows,
                                   uint8_t lo, uint32_t sign) {
    const uint8x16_t vlo = vdupq_n_u8(lo), k63 = vdupq_n_u8(63);
    uint8x16_t m = vdupq_n_u8(0);
    for(int r = 0; r < rows; r++) {
        const uint8_t* q = qual + (size_t)r * stride;
        const int len = lens[r];
        const int full = len >> 4;
        for(int v = 0; v < full; v++) {
            const uint8x16_t x = vsubq_u8(vld1q_u8(q + 16 * v), vlo);
            m = vmaxq_u8(m, x);
            const uint16x8_t p = vreinterpretq_u16_u8(vandq_u8(x, k63));
            const uint16x8_t cell = vsliq_n_u16(p, vshrq_n_u16(p, 8), 6);
            const uint64_t a = vgetq_lane_u64(vreinterpretq_u64_u16(cell), 0);
            const uint64_t b = vgetq_lane_u64(vreinterpretq_u64_u16(cell), 1);
            // four tables: equal neighbouring pairs are the usual case, and increments of one cell
            // have to wait for each other
            q2[a & 0xFFFF] += sign;                         q2[T2_Q2_TABLE + ((a >> 16) & 0xFFFF)] += sign;
            q2[2 * T2_Q2_TABLE + ((a >> 32) & 0xFFFF)] += sign; q2[3 * T2_Q2_TABLE + (a >> 48)] += sign;
            q2[b & 0xFFFF] += sign;                         q2[T2_Q2_TABLE + ((b >> 16) & 0xFFFF)] += sign;
            q2[2 * T2_Q2_TABLE + ((b >> 32) & 0xFFFF)] += sign; q2[3 * T2_Q2_TABLE + (b >> 48)] += sign;
        }
        for(int i = 16 * full; i < len; i++)
            q2[(i & 3) * T2_Q2_TABLE + 4096 + q[i]] += sign;
    }
    return vmaxvq_u8(m);
}

void Stats::t2FoldQual() {
    if(!mT2Q2Pending)
        return;
    for(int t = 0; t < 4; t++) {
        uint32_t* q2 = mT2Q2 + t * T2_Q2_TABLE;
        for(unsigned y = 0; y < 4096; y++) {
            const uint32_t n = q2[y];
            if(n) {
                mBaseQualHistogram[(mT2QLo + (y & 63)) & 127] += n;
                mBaseQualHistogram[(mT2QLo + (y >> 6)) & 127] += n;
                q2[y] = 0;
            }
        }
        for(unsigned u = 0; u < 256; u++) {
            mBaseQualHistogram[u & 127] += q2[4096 + u];
            q2[4096 + u] = 0;
        }
    }
    mT2Q2Pending = 0;
}

void Stats::t2Flush() {
    const int R = mT2Rows;
    if(R == 0)
        return;
    const int L = mT2MaxLen;
    const int L16 = t2Round16(L);
    const int stride = mT2Stride;

    // pad[c]: rows that do not reach cycle c. Rows are padded up to L16.
    int pad[T2_MAXLEN + 16];
    if(mT2MinLen == L) {
        for(int c = 0; c < L; c++) pad[c] = 0;
    } else {
        memset(pad, 0, sizeof(int) * L16);
        for(int r = 0; r < R; r++) {
            const int len = mT2Len[r];
            const int p = t2Round16(len);
            if(p < L16) {
                memset(mT2Seq + (size_t)r * stride + p, T2_PADBASE, L16 - p);
                memset(mT2Qual + (size_t)r * stride + p, T2_QXOR, L16 - p);
            }
            if(len < L) pad[len]++;
        }
        int run = 0;
        for(int c = 0; c < L; c++) { run += pad[c]; pad[c] = run; }
    }

    // per-cycle counts and quality sums. Buckets 1, 3 and 4 are counted; bucket 7 gets what is left
    // of the R rows and of the total quality sum, which is right when every byte is in one of the
    // four buckets. The rows flagged at insertion hold all other bytes; they are corrected below.
    const uint8x16_t seven = vdupq_n_u8(7), k1 = vdupq_n_u8(1), k3 = vdupq_n_u8(3), k4 = vdupq_n_u8(4);
    const uint8x16_t qx = vdupq_n_u8(T2_QXOR);
    static const int BK[3] = {1, 3, 4};
    for(int c0 = 0; c0 < L; c0 += 16) {
        uint8x16_t c1 = vdupq_n_u8(0), c3 = c1, c4 = c1;
        uint16x8_t s1l = vdupq_n_u16(0), s1h = s1l, s3l = s1l, s3h = s1l, s4l = s1l, s4h = s1l, stl = s1l, sth = s1l;
        const uint8_t* sp = mT2Seq + c0;
        const uint8_t* qp = mT2Qual + c0;
        for(int r = 0; r < R; r++) {
            const uint8x16_t b = vandq_u8(vld1q_u8(sp), seven);
            const uint8x16_t x = veorq_u8(vld1q_u8(qp), qx);
            sp += stride;
            qp += stride;
            const uint8x16_t m1 = vceqq_u8(b, k1), m3 = vceqq_u8(b, k3), m4 = vceqq_u8(b, k4);
            c1 = vsubq_u8(c1, m1);
            c3 = vsubq_u8(c3, m3);
            c4 = vsubq_u8(c4, m4);
            const uint8x16_t x1 = vandq_u8(x, m1), x3 = vandq_u8(x, m3), x4 = vandq_u8(x, m4);
            s1l = vaddw_u8(s1l, vget_low_u8(x1)); s1h = vaddw_high_u8(s1h, x1);
            s3l = vaddw_u8(s3l, vget_low_u8(x3)); s3h = vaddw_high_u8(s3h, x3);
            s4l = vaddw_u8(s4l, vget_low_u8(x4)); s4h = vaddw_high_u8(s4h, x4);
            stl = vaddw_u8(stl, vget_low_u8(x)); sth = vaddw_high_u8(sth, x);
        }
        uint8_t cnt[3][16];
        uint16_t sum[4][16];
        vst1q_u8(cnt[0], c1); vst1q_u8(cnt[1], c3); vst1q_u8(cnt[2], c4);
        vst1q_u16(sum[0], s1l); vst1q_u16(sum[0] + 8, s1h);
        vst1q_u16(sum[1], s3l); vst1q_u16(sum[1] + 8, s3h);
        vst1q_u16(sum[2], s4l); vst1q_u16(sum[2] + 8, s4h);
        vst1q_u16(sum[3], stl); vst1q_u16(sum[3] + 8, sth);
        const int n = min(16, L - c0);
        long num7[16], sum7[16];
        for(int l = 0; l < n; l++) {
            num7[l] = R - (long)cnt[0][l] - cnt[1][l] - cnt[2][l];
            sum7[l] = (long)sum[3][l] - sum[0][l] - sum[1][l] - sum[2][l];
            cnt[0][l] -= (uint8_t)pad[c0 + l];   // padding bytes are bucket 1 with a zero in the sum
        }
        for(int k = 0; k < 3; k++) {
            long* cc = mCycleBaseContents[BK[k]] + c0;
            long* qq = mCycleBaseQual[BK[k]] + c0;
            for(int l = 0; l < n; l++) {
                const long num = cnt[k][l];
                cc[l] += num;
                qq[l] += (long)sum[k][l] - T2_QBIAS * num;
            }
        }
        long* cc = mCycleBaseContents[7] + c0;
        long* qq = mCycleBaseQual[7] + c0;
        for(int l = 0; l < n; l++) {
            cc[l] += num7[l];
            qq[l] += sum7[l] - T2_QBIAS * num7[l];
        }
    }
    // bytes of buckets 0, 2, 5 and 6 (N, lower-case n, ...) were counted as bucket 7: move them
    for(int o = 0; o < mT2Others; o++) {
        const int r = mT2Other[o];
        const uint8_t* s = mT2Seq + (size_t)r * stride;
        const char* q = (const char*)(mT2Qual + (size_t)r * stride);
        const int len = mT2Len[r];
        for(int c = 0; c < len; c++) {
            const int b = s[c] & 7;
            if(!((0x9A >> b) & 1)) {
                mCycleBaseContents[b][c]++;
                mCycleBaseQual[b][c] += (q[c] - 33);
                mCycleBaseContents[7][c]--;
                mCycleBaseQual[7][c] -= (q[c] - 33);
            }
        }
    }
    mT2Others = 0;

    // quality histogram. Three exact ways, tried in this order of cost: a list of up to eight
    // values, a 64-wide window, byte by byte. mT2QSeen holds every value met while counting byte
    // by byte, so the choice only ever moves towards the general way.
    bool histDone = false;
    if(mT2QN > 0) {
        long counts[8] = {0, 0, 0, 0, 0, 0, 0, 0};
        uint8_t vals[8];
        for(int k = 0; k < 8; k++)
            vals[k] = k < mT2QN ? mT2QVals[k] : mT2QVals[0];
        if(mT2QN <= 4)
            t2QualCounts<4>(mT2Qual, stride, mT2Len, R, vals, counts);
        else
            t2QualCounts<8>(mT2Qual, stride, mT2Len, R, vals, counts);
        long total = 0;
        for(int k = 0; k < mT2QN; k++) {
            if(vals[k] == T2_QXOR)
                counts[k] -= mT2TailPad;   // only the rows' own last vectors were scanned
            total += counts[k];
        }
        if(total == mT2Bases) {   // the listed values are distinct, so every base matched one
            for(int k = 0; k < mT2QN; k++)
                mBaseQualHistogram[vals[k] & 127] += counts[k];
            histDone = true;
        }
    } else if(mT2QWin) {
        if(t2QualPairs(mT2Q2, mT2Qual, stride, mT2Len, R, mT2QLo, 1) <= 63) {
            mT2Q2Pending += (uint64_t)mT2Bases;   // at least as many as the increments made
            histDone = true;
        } else {
            t2QualPairs(mT2Q2, mT2Qual, stride, mT2Len, R, mT2QLo, (uint32_t)-1);
            mT2Q2Pending += 1;   // cells are back to their values; make sure a fold still runs
        }
        if(mT2Q2Pending >= T2_K6_FOLD)
            t2FoldQual();
    }
    if(!histDone) {
        uint32_t h[8][256];   // eight tables: runs of one value are the usual case
        memset(h, 0, sizeof(h));
        for(int r = 0; r < R; r++) {
            const uint8_t* q = mT2Qual + (size_t)r * stride;
            const int len = mT2Len[r];
            for(int i = 0; i < len; i++)
                h[i & 7][q[i]]++;
        }
        for(int k = 0; k < mT2QN; k++)
            mT2QSeen[mT2QVals[k]] = 1;
        int distinct = 0, lowest = 255, highest = 0;
        for(int u = 0; u < 256; u++) {
            const long num = (long)h[0][u] + h[1][u] + h[2][u] + h[3][u] + h[4][u] + h[5][u] + h[6][u] + h[7][u];
            if(num) {
                mBaseQualHistogram[u & 127] += num;
                mT2QSeen[u] = 1;
            }
            if(mT2QSeen[u]) {
                if(distinct < 8)
                    mT2QVals[distinct] = (uint8_t)u;
                distinct++;
                if(u < lowest) lowest = u;
                highest = u;
            }
        }
        t2FoldQual();   // before the window may move
        mT2QN = distinct <= 8 ? distinct : 0;
        mT2QWin = distinct > 8 && highest - lowest <= 63;
        if(mT2QWin) {
            // centre the seen range in the window, inside 0..255
            int lo = lowest - (63 - (highest - lowest)) / 2;
            if(lo < 0) lo = 0;
            if(lo > 192) lo = 192;
            mT2QLo = (uint8_t)lo;
            if(!mT2Q2) {
                mT2Q2 = new uint32_t[4 * T2_Q2_TABLE];
                memset(mT2Q2, 0, sizeof(uint32_t) * 4 * T2_Q2_TABLE);
            }
        }
    }

    mT2Rows = 0;
    mT2MaxLen = 0;
    mT2MinLen = INT_MAX;
    mT2Bases = 0;
    mT2TailPad = 0;
}

#endif // FASTP_T2

void Stats::foldQualHist() {
#ifdef FASTP_T2
    t2Flush();
    t2FoldKmer();
    t2FoldQual();
#endif
    for (int t = 0; t < 4; t++) {
        for (int q = 0; q < 128; q++) {
            mBaseQualHistogram[q] += mQualHistSplit[t][q];
            mQualHistSplit[t][q] = 0;
        }
    }
    if (mStageReads) {
        for (int b = 0; b < 8; b++) {
            uint64_t* st = mCycleStage + b * (long)mBufLen;
            for (int c = 0; c < mBufLen; c++) {
                uint64_t v = st[c];
                if (v) {
                    long cnt = (long)(v >> 40);
                    long sum = (long)(v & ((1ull << 40) - 1));
                    mCycleBaseContents[b][c] += cnt;
                    mCycleBaseQual[b][c] += sum - 161 * cnt;
                    st[c] = 0;
                }
            }
        }
        mStageReads = 0;
    }
}

void Stats::summarize(bool forced) {
    foldQualHist();
    if(summarized && !forced)
        return;

    // Each input base belongs to exactly one (ASCII & 7) bucket. Recover
    // the two linear totals once per summary, rather than updating them
    // for every base in every pre- and post-filter statistics pass.
    for(int c=0; c<mBufLen; c++) {
        long bases = 0;
        long quality = 0;
        for(int b=0; b<8; b++) {
            bases += mCycleBaseContents[b][c];
            quality += mCycleBaseQual[b][c];
        }
        mCycleTotalBase[c] = bases;
        mCycleTotalQual[c] = quality;
    }

    // first get the cycle and count total bases
    for(int c=0; c<mBufLen; c++) {
        mBases += mCycleTotalBase[c];
        if (mCycleTotalBase[c] == 0){
            mCycles = c;
            break;
        }
    }
    if(mCycleTotalBase[mBufLen-1]>0)
        mCycles = mBufLen;

    // The raw-quality histogram already contains every quality character.
    // Keep both cumulative layers used by the original forced-summary path.
    for(int q='5'; q<128; q++)
        mQ20Summarized += mBaseQualHistogram[q];
    for(int q='?'; q<128; q++)
        mQ30Summarized += mBaseQualHistogram[q];
    mQ20Total += mQ20Summarized;
    mQ30Total += mQ30Summarized;

    // Base content
    for(int i=0; i<8; i++) {
        for(int c=0; c<mCycles; c++) {
            mBaseContents[i] += mCycleBaseContents[i][c];
        }
    }

    for(char c=40; c<127-33; c++) {
        mQ40Total += mBaseQualHistogram[c+33];
    }


    // quality curve for mean qual
    double* meanQualCurve = new double[mCycles];
    memset(meanQualCurve, 0, sizeof(double)*mCycles);
    for(int c=0; c<mCycles; c++) {
        meanQualCurve[c] = (double)mCycleTotalQual[c] / (double)mCycleTotalBase[c];
    }
    mQualityCurves["mean"] = meanQualCurve;

    // quality curves and base content curves for different nucleotides
    char alphabets[5] = {'A', 'T', 'C', 'G', 'N'};
    for(int i=0; i<5; i++) {
        char base = alphabets[i];
        // get last 3 bits
        char b = base & 0x07;
        double* qualCurve = new double[mCycles];
        memset(qualCurve, 0, sizeof(double)*mCycles);
        double* contentCurve = new double[mCycles];
        memset(contentCurve, 0, sizeof(double)*mCycles);
        for(int c=0; c<mCycles; c++) {
            if(mCycleBaseContents[b][c] == 0)
                qualCurve[c] = meanQualCurve[c];
            else
                qualCurve[c] = (double)mCycleBaseQual[b][c] / (double)mCycleBaseContents[b][c];
            contentCurve[c] = (double)mCycleBaseContents[b][c] / (double)mCycleTotalBase[c];
        }
        mQualityCurves[string(1, base)] = qualCurve;
        mContentCurves[string(1, base)] = contentCurve;
    }

    // GC content curve
    double* gcContentCurve = new double[mCycles];
    memset(gcContentCurve, 0, sizeof(double)*mCycles);
    char gBase = 'G' & 0x07;
    char cBase = 'C' & 0x07;
    for(int c=0; c<mCycles; c++) {
        gcContentCurve[c] = (double)(mCycleBaseContents[gBase][c] + mCycleBaseContents[cBase][c]) / (double)mCycleTotalBase[c];
    }
    mContentCurves["GC"] = gcContentCurve;

    mKmerMin = mKmer[0];
    mKmerMax = mKmer[0];
    for(int i=0; i<mKmerBufLen; i++) {
        if(mKmer[i] > mKmerMax)
            mKmerMax = mKmer[i];
        if(mKmer[i] < mKmerMin)
            mKmerMin = mKmer[i];
    }

    summarized = true;
}

int Stats::getMeanLength() {
    if(mReads == 0)
        return 0.0;
    else
        return mLengthSum/mReads;
}

void Stats::statRead(Read* r) {
    statReadImpl(r->mSeq->c_str(), r->mQuality->c_str(), r->length(), r);
}

// F1: statRead for a read given as raw text. The caller guarantees overrepresentation analysis is off
// (the only part of statRead that needs the Read object).
void Stats::statReadRaw(const char* seq, const char* qual, int len) {
    statReadImpl(seq, qual, len, NULL);
}

// F1: the unchanged body of statRead; seqstr/qualstr/len are what it read from the Read object
inline void Stats::statReadImpl(const char* seqstr, const char* qualstr, int len, Read* r) {

    mLengthSum += len;

    if(mBufLen < len) {
        extendBuffer(max(len + 100, (int)(len * 1.5)));
    }
    mLastSeq = NULL;
    mLastQual = NULL;

    // candidate: the 5-mer ending at i is counted iff i >= 4 and bases i-4..i are all A/C/G/T (the
    // original incremental/recompute branches compute exactly this); a run counter of consecutive
    // valid bases and a rolling 10-bit value give the same counts without the branches.
#ifdef FASTP_T2
    if(len <= T2_MAXLEN) {
        // T2: copy into the batch; foldQualHist() adds the batch to the arrays
        if(len > 0)
            t2Insert(seqstr, qualstr, len);
    } else
#endif
    {
    int run = 0;
    unsigned kmer = 0;
    uint64_t* const st = mCycleStage;
    for(int i=0; i<len; i++) {
        char base = seqstr[i];
        char qual = qualstr[i];
        // get last 3 bits
        char b = base & 0x07;

        mQualHistSplit[i & 3][qual]++;

        // one packed update instead of mCycleBaseContents[b][i]++ and mCycleBaseQual[b][i] += qual-33;
        // (qual-33)+161 is in [0, 383] for any char, and a cell gains one count per read, so neither
        // field can overflow before the fold every 2^24-1 reads
        st[b * (long)mBufLen + i] += (1ull << 40) + (uint64_t)((int)(qual - 33) + 161);

        int val = base2val(base);
        run = val < 0 ? 0 : run + 1;
        kmer = ((kmer << 2) | (unsigned)(val & 3)) & 0x3FF;
        if(run >= 5)
            mKmer[kmer]++;
    }
#ifndef FASTP_STAGE_FOLD
#define FASTP_STAGE_FOLD ((1L << 24) - 1)   // tests build with a tiny value to exercise the fold
#endif
    if (++mStageReads >= FASTP_STAGE_FOLD)
        foldQualHist();
    }

    // do overrepresentation analysis for 1 of every 100 reads
    if(mOptions->overRepAnalysis.enabled) {
        if(mReads % mOptions->overRepAnalysis.sampling == 0) {
            const int steps[5] = {10, 20, 40, 100, min(150, mEvaluatedSeqLen-2)};
            for(int s=0; s<5; s++) {
                int step = steps[s];
                for(int i=0; i<len-step; i++) {
                    string seq = r->mSeq->substr(i, step);
                    if(mOverRepSeq.count(seq)>0) {
                        mOverRepSeq[seq]++;
                        for(int p = i; p < seq.length() + i && p < mEvaluatedSeqLen; p++) {
                            mOverRepSeqDist[seq][p]++;
                        }
                        i+=step;
                    }
                }
            }
        }
    }

    mReads++;
}

// Branchless base-to-value lookup (A=0, T=1, C=2, G=3, else=-1)
static const int BASE2VAL[256] = {
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x00-0x0F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x10-0x1F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x20-0x2F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x30-0x3F
    -1, 0,-1, 2,-1,-1,-1, 3,-1,-1,-1,-1,-1,-1,-1,-1, // 0x40-0x4F: A=0, C=2, G=3
    -1,-1,-1,-1, 1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x50-0x5F: T=1
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x60-0x6F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x70-0x7F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x80-0x8F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0x90-0x9F
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xA0-0xAF
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xB0-0xBF
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xC0-0xCF
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xD0-0xDF
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xE0-0xEF
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1, // 0xF0-0xFF
};

int Stats::base2val(char base) {
    return BASE2VAL[static_cast<unsigned char>(base)];
}

int Stats::getCycles() {
    if(!summarized)
        summarize();
    return mCycles;
}

long Stats::getReads() {
    if(!summarized)
        summarize();
    return mReads;
}

long Stats::getBases() {
    if(!summarized)
        summarize();
    return mBases;
}

long Stats::getQ20() {
    if(!summarized)
        summarize();
    return mQ20Total;
}

long Stats::getQ30() {
    if(!summarized)
        summarize();
    return mQ30Total;
}

long Stats::getQ40() {
    if(!summarized)
        summarize();
    return mQ40Total;
}

long* Stats::getQualHist() {
    foldQualHist();
    return mBaseQualHistogram;
}

long Stats::getGCNumber() {
    if(!summarized)
        summarize();
    return mBaseContents['G' & 0x07] + mBaseContents['C' & 0x07];
}

void Stats::print() {
    if(!summarized) {
        summarize();
    }
    cerr << "total reads: " << mReads << endl;
    cerr << "total bases: " << mBases << endl;
    cerr << "Q20 bases: " << mQ20Total << "(" << (mQ20Total*100.0)/mBases << "%)" << endl;
    cerr << "Q30 bases: " << mQ30Total << "(" << (mQ30Total*100.0)/mBases << "%)" << endl;
    cerr << "Q40 bases: " << mQ40Total << "(" << (mQ40Total*100.0)/mBases << "%)" << endl;
}

void Stats::reportJson(ofstream& ofs, string padding) {
    foldQualHist();   // T2: mKmer is read below; a no-op after summarize()
    ofs << "{" << endl;

    ofs << padding << "\t" << "\"total_reads\": " << mReads << "," << endl;
    ofs << padding << "\t" << "\"total_bases\": " << mBases << "," << endl;
    ofs << padding << "\t" << "\"q20_bases\": " << mQ20Total << "," << endl;
    ofs << padding << "\t" << "\"q30_bases\": " << mQ30Total << "," << endl;
    ofs << padding << "\t" << "\"q40_bases\": " << mQ40Total << "," << endl;
    ofs << padding << "\t" << "\"total_cycles\": " << mCycles << "," << endl;

    // quality curves
    string qualNames[5] = {"A", "T", "C", "G", "mean"};
    ofs << padding << "\t" << "\"quality_curves\": {" << endl;
    for(int i=0 ;i<5; i++) {
        string name=qualNames[i];
        double* curve = mQualityCurves[name];
        ofs << padding << "\t\t" << "\"" << name << "\":[";
        for(int c = 0; c<mCycles; c++) {
            ofs << curve[c];
            // not the end
            if(c != mCycles - 1)
                ofs << ",";
        }
        ofs << "]";
        // not the end;
        if(i != 5-1)
            ofs << ",";
        ofs << endl; 
    }
    ofs << padding << "\t" << "}," << endl;

    // content curves
    string contentNames[6] = {"A", "T", "C", "G", "N", "GC"};
    ofs << padding << "\t" << "\"content_curves\": {" << endl;
    for(int i=0 ;i<6; i++) {
        string name=contentNames[i];
        double* curve = mContentCurves[name];
        ofs << padding << "\t\t" << "\"" << name << "\":[";
        for(int c = 0; c<mCycles; c++) {
            ofs << curve[c];
            // not the end
            if(c != mCycles - 1)
                ofs << ",";
        }
        ofs << "]";
        // not the end;
        if(i != 6-1)
            ofs << ",";
        ofs << endl; 
    }
    ofs << padding << "\t" << "}," << endl;

    // KMER counting
    ofs << padding << "\t" << "\"kmer_count\": {" << endl;
    for(int i=0; i<64; i++) {
        string first = kmer3(i);
        for(int j=0; j<16; j++) {
            int target = (i<<4) + j;
            long count = mKmer[target];
            string last = kmer2(j);
            ofs << padding << "\t\t\"" << first << last << "\":" << count;
            if(j != 16-1)
                ofs << ",";
        }
        if(i != 64-1)
            ofs << "," << endl;
        else
            ofs << endl;
    }
    ofs << padding << "\t" << "}," << endl;

    // over represented seqs
    map<string, long>::iterator iter;
    bool first = true;
    ofs << padding << "\t" << "\"overrepresented_sequences\": {" << endl;
    for(iter=mOverRepSeq.begin(); iter!=mOverRepSeq.end(); iter++) {
        string seq = iter->first;
        long count = iter->second;
        if(!overRepPassed(seq, count))
            continue;
        if(!first) {
            ofs << "," << endl;
        } else
            first = false;
        ofs << padding << "\t\t\"" << seq <<  "\":" << count;
    }
    ofs << padding << "\t" << "}" << endl;

    ofs << padding << "}," << endl;
}

string Stats::list2string(double* list, int size) {
    stringstream ss;
    for(int i=0; i<size; i++) {
        ss << list[i];
        if(i < size-1)
            ss << ",";
    }
    return ss.str();
}

string Stats::list2string(double* list, int size, long* coords) {
    stringstream ss;
    for(int i=0; i<size; i++) {
        // coords is 1,2,3,...
        long start = 0;
        if(i>0)
            start = coords[i-1];
        long end = coords[i];

        double total = 0.0;
        for(int k=start; k<end; k++)
            total += list[k];

        // get average
        if(end == start)
            ss << "0.0";
        else
            ss << total / (end - start);
        //ss << list[coords[i]-1];
        if(i < size-1)
            ss << ",";
    }
    return ss.str();
}

string Stats::list2string(long* list, int size) {
    stringstream ss;
    for(int i=0; i<size; i++) {
        ss << list[i];
        if(i < size-1)
            ss << ",";
    }
    return ss.str();
}

void Stats::reportHtml(ofstream& ofs, string filteringType, string readName) {
    reportHtmlQuality(ofs, filteringType, readName);
    reportHtmlContents(ofs, filteringType, readName);
    reportHtmlKMER(ofs, filteringType, readName);
    if(mOptions->overRepAnalysis.enabled) {
        reportHtmlORA(ofs, filteringType, readName);
    }
}

bool Stats::overRepPassed(string& seq, long count) {
    int s = mOptions->overRepAnalysis.sampling;
    switch(seq.length()) {
        case 10:
            return s * count > 500;
        case 20:
            return s * count > 200;
        case 40:
            return s * count > 100;
        case 100:
            return s * count > 50;
        default:
            return s * count > 20;
    }
}

void Stats::reportHtmlORA(ofstream& ofs, string filteringType, string readName) {
    // over represented seqs
    double dBases = mBases;
    map<string, long>::iterator iter;
    int displayed = 0;

    // KMER
    string subsection = filteringType + ": " + readName + ": overrepresented sequences";
    string divName = replace(subsection, " ", "_");
    divName = replace(divName, ":", "_");
    string title = "";

    ofs << "<div class='subsection_title'><a title='click to hide/show' onclick=showOrHide('" << divName << "')>" + subsection + "</a></div>\n";
    ofs << "<div  id='" << divName << "'>\n";
    ofs << "<div class='sub_section_tips'>Sampling rate: 1 / " << mOptions->overRepAnalysis.sampling << "</div>\n";
    ofs << "<table class='summary_table'>\n";
    ofs << "<tr style='font-weight:bold;'><td>overrepresented sequence</td><td>count (% of bases)</td><td>distribution: cycle 1 ~ cycle " << mEvaluatedSeqLen << "</td></tr>"<<endl;
    int found = 0;
    for(iter=mOverRepSeq.begin(); iter!=mOverRepSeq.end(); iter++) {
        string seq = iter->first;
        long count = iter->second;
        if(!overRepPassed(seq, count))
            continue;
        found++;
        double percent = (100.0 * count * seq.length() * mOptions->overRepAnalysis.sampling)/dBases;
        ofs << "<tr>";
        ofs << "<td width='400' style='word-break:break-all;font-size:8px;'>" << seq << "</td>";
        ofs << "<td width='200'>" << count << " (" << to_string(percent) <<"%)</td>";
        ofs << "<td width='250'><canvas id='" << divName << "_" << seq << "' width='240' height='20'></td>";
        ofs << "</tr>" << endl;
    }
    if(found == 0)
        ofs << "<tr><td style='text-align:center' colspan='3'>not found</td></tr>" << endl;
    ofs << "</table>\n";
    ofs << "</div>\n";

    // output the JS
    ofs << "<script language='javascript'>" << endl;
    ofs << "var seqlen = " << mEvaluatedSeqLen << ";" << endl;
    ofs << "var orp_dist = {" << endl;
    bool first = true;
    for(iter=mOverRepSeq.begin(); iter!=mOverRepSeq.end(); iter++) {
        string seq = iter->first;
        long count = iter->second;
        if(!overRepPassed(seq, count))
            continue;

        if(!first) {
            ofs << "," << endl;
        } else
            first = false;
        ofs << "\t\"" << divName << "_" << seq << "\":[";
        for(int i=0; i<mEvaluatedSeqLen; i++){
            if(i !=0 )
                ofs << ",";
            ofs << mOverRepSeqDist[seq][i];
        }
        ofs << "]";
    }
    ofs << "\n};" << endl;

    ofs << "for (seq in orp_dist) {"<< endl;
    ofs << "    var cvs = document.getElementById(seq);"<< endl;
    ofs << "    var ctx = cvs.getContext('2d'); "<< endl;
    ofs << "    var data = orp_dist[seq];"<< endl;
    ofs << "    var w = 240;"<< endl;
    ofs << "    var h = 20;"<< endl;
    ofs << "    ctx.fillStyle='#cccccc';"<< endl;
    ofs << "    ctx.fillRect(0, 0, w, h);"<< endl;
    ofs << "    ctx.fillStyle='#0000FF';"<< endl;
    ofs << "    var maxVal = 0;"<< endl;
    ofs << "    for(d=0; d<seqlen; d++) {"<< endl;
    ofs << "        if(data[d]>maxVal) maxVal = data[d];"<< endl;
    ofs << "    }"<< endl;
    ofs << "    var step = (seqlen-1) /  (w-1);"<< endl;
    ofs << "    for(x=0; x<w; x++){"<< endl;
    ofs << "        var target = step * x;"<< endl;
    ofs << "        var val = data[Math.floor(target)];"<< endl;
    ofs << "        var y = Math.floor((val / maxVal) * h);"<< endl;
    ofs << "        ctx.fillRect(x,h-1, 1, -y);"<< endl;
    ofs << "    }"<< endl;
    ofs << "}"<< endl;
    ofs << "</script>"<< endl;
}

bool Stats::isLongRead() {
    return mCycles > 300;
}

void Stats::reportHtmlKMER(ofstream& ofs, string filteringType, string readName) {

    // KMER
    string subsection = filteringType + ": " + readName + ": KMER counting";
    string divName = replace(subsection, " ", "_");
    divName = replace(divName, ":", "_");
    string title = "";

    ofs << "<div class='subsection_title'><a title='click to hide/show' onclick=showOrHide('" << divName << "')>" + subsection + "</a></div>\n";
    ofs << "<div  id='" << divName << "'>\n";
    ofs << "<div class='sub_section_tips'>Darker background means larger counts. The count will be shown on mouse over.</div>\n";
    ofs << "<table class='kmer_table' style='width:680px;'>\n";
    ofs << "<tr>";
    ofs << "<td></td>";
    // the heading row
    for(int h=0; h<16; h++) 
        ofs << "<td style='color:#333333'>" << kmer2(h) << "</td>";
    ofs << "</tr>\n";
    // content
    for(int i=0; i<64; i++) {
        ofs << "<tr>";

        ofs << "<td style='color:#333333'>" << kmer3(i) << "</td>";
        for(int j=0; j<16; j++) {
            ofs << makeKmerTD(i,j) ;
        }
        ofs << "</tr>\n";
    }
    ofs << "</table>\n";
    ofs << "</div>\n";
}

string Stats::makeKmerTD(int i, int j) {
    int target = (i<<4) + j;
    long val = mKmer[target];
    // 3bp + 2bp = 5bp
    string first = kmer3(i);
    string last = kmer2(j);
    string kmer = first+last;
    double meanBases = (double)(mBases+1) / mKmerBufLen;
    double prop = val / meanBases;
    double frac = 0.5;
    if(prop > 2.0) 
        frac = (prop-2.0)/20.0 + 0.5;
    else if(prop< 0.5)
        frac = prop;

    frac = max(0.01, min(1.0, frac));
    int r = (1.0-frac) * 255;
    int g = r;
    int b = r;
    stringstream ss;
    ss << "<td style='background:#"; 
    if(r<16)
        ss << "0";
    ss<<hex<<r;
    if(g<16)
        ss << "0";
    ss<<hex<<g;
    if(b<16)
        ss << "0";
    ss<<hex<<b;
    ss << dec << "' title='"<< kmer << ": " << val << "\n" << prop << " times as mean value'>";
    ss << kmer << "</td>";
    return ss.str();
}

string Stats::kmer3(int val) {
    const char bases[4] = {'A', 'T', 'C', 'G'};
    string ret(3, ' ');
    ret[0] = bases[(val & 0x30) >> 4];
    ret[1] = bases[(val & 0x0C) >> 2];
    ret[2] = bases[(val & 0x03)];
    return ret;
}

string Stats::kmer2(int val) {
    const char bases[4] = {'A', 'T', 'C', 'G'};
    string ret(2, ' ');
    ret[0] = bases[(val & 0x0C) >> 2];
    ret[1] = bases[(val & 0x03)];
    return ret;
}

void Stats::reportHtmlQuality(ofstream& ofs, string filteringType, string readName) {

    // quality
    string subsection = filteringType + ": " + readName + ": quality";
    string divName = replace(subsection, " ", "_");
    divName = replace(divName, ":", "_");
    string title = "";

    ofs << "<div class='subsection_title'><a title='click to hide/show' onclick=showOrHide('" << divName << "')>" + subsection + "</a></div>\n";
    ofs << "<div id='" + divName + "'>\n";
    ofs << "<div class='sub_section_tips'>Value of each position will be shown on mouse over.</div>\n";
    ofs << "<div class='figure' id='plot_" + divName + "'></div>\n";
    ofs << "</div>\n";
    
    string alphabets[5] = {"A", "T", "C", "G", "mean"};
    string colors[5] = {"rgba(128,128,0,1.0)", "rgba(128,0,128,1.0)", "rgba(0,255,0,1.0)", "rgba(0,0,255,1.0)", "rgba(20,20,20,1.0)"};
    ofs << "\n<script type=\"text/javascript\">" << endl;
    string json_str = "var data=[";

    long *x = new long[mCycles];
    int total = 0;
    if(!isLongRead()) {
        for(int i=0; i<mCycles; i++){
            x[total] = i+1;
            total++;
        }
    } else {
        const int fullSampling = 40;
        for(int i=0; i<fullSampling && i<mCycles; i++){
            x[total] = i+1;
            total++;
        }
        // down sampling if it's too long
        if(mCycles>fullSampling) {
            double pos = fullSampling;
            while(true){
                pos *= 1.05;
                if(pos >= mCycles)
                    break;
                x[total] = (int)pos;
                total++;
            }
            // make sure lsat one is contained
            if(x[total-1] != mCycles){
                x[total] = mCycles;
                total++;
            }
        }
    }
    // four bases
    for (int b = 0; b<5; b++) {
        string base = alphabets[b];
        json_str += "{";
        json_str += "x:[" + list2string(x, total) + "],";
        json_str += "y:[" + list2string(mQualityCurves[base], total, x) + "],";
        json_str += "name: '" + base + "',";
        json_str += "mode:'lines',";
        json_str += "line:{color:'" + colors[b] + "', width:1}\n";
        json_str += "},";
    }
    json_str += "];\n";
    json_str += "var layout={title:'" + title + "', xaxis:{title:'position'";
    // use log plot if it's too long
    if(isLongRead()) {
        json_str += ",type:'log'";
    }
    json_str += "}, yaxis:{title:'quality'}};\n";
    json_str += "Plotly.newPlot('plot_" + divName + "', data, layout);\n";

    ofs << json_str;
    ofs << "</script>" << endl;

    delete[] x;
}

void Stats::reportHtmlContents(ofstream& ofs, string filteringType, string readName) {

    // content
    string subsection = filteringType + ": " + readName + ": base contents";
    string divName = replace(subsection, " ", "_");
    divName = replace(divName, ":", "_");
    string title = "";

    ofs << "<div class='subsection_title'><a title='click to hide/show' onclick=showOrHide('" << divName << "')>" + subsection + "</a></div>\n";
    ofs << "<div id='" + divName + "'>\n";
    ofs << "<div class='sub_section_tips'>Value of each position will be shown on mouse over.</div>\n";
    ofs << "<div class='figure' id='plot_" + divName + "'></div>\n";
    ofs << "</div>\n";
    
    string alphabets[6] = {"A", "T", "C", "G", "N", "GC"};
    string colors[6] = {"rgba(128,128,0,1.0)", "rgba(128,0,128,1.0)", "rgba(0,255,0,1.0)", "rgba(0,0,255,1.0)", "rgba(255, 0, 0, 1.0)", "rgba(20,20,20,1.0)"};
    ofs << "\n<script type=\"text/javascript\">" << endl;
    string json_str = "var data=[";

    long *x = new long[mCycles];
    int total = 0;
    if(!isLongRead()) {
        for(int i=0; i<mCycles; i++){
            x[total] = i+1;
            total++;
        }
    } else {
        const int fullSampling = 40;
        for(int i=0; i<fullSampling && i<mCycles; i++){
            x[total] = i+1;
            total++;
        }
        // down sampling if it's too long
        if(mCycles>fullSampling) {
            double pos = fullSampling;
            while(true){
                pos *= 1.05;
                if(pos >= mCycles)
                    break;
                x[total] = (int)pos;
                total++;
            }
            // make sure lsat one is contained
            if(x[total-1] != mCycles){
                x[total] = mCycles;
                total++;
            }
        }
    }
    // four bases
    for (int b = 0; b<6; b++) {
        string base = alphabets[b];
        long count = 0;
        if(base.size()==1) {
            char b = base[0] & 0x07;
            count = mBaseContents[b];
        } else {
            count = mBaseContents['G' & 0x07] + mBaseContents['C' & 0x07] ;
        }

        string percentage;
        if (mBases != 0) {
            percentage = to_string((double)count * 100.0 / mBases);
        } else {
            percentage = "-nan";
        }

        if(percentage.length()>5)
            percentage = percentage.substr(0,5);
        string name = base + "(" + percentage + "%)"; 

        json_str += "{";
        json_str += "x:[" + list2string(x, total) + "],";
        json_str += "y:[" + list2string(mContentCurves[base], total, x) + "],";
        json_str += "name: '" + name + "',";
        json_str += "mode:'lines',";
        json_str += "line:{color:'" + colors[b] + "', width:1}\n";
        json_str += "},";
    }
    json_str += "];\n";
    json_str += "var layout={title:'" + title + "', xaxis:{title:'position'";
    // use log plot if it's too long
    if(isLongRead()) {
        json_str += ",type:'log'";
    }
    json_str += "}, yaxis:{title:'base content ratios'}};\n";
    json_str += "Plotly.newPlot('plot_" + divName + "', data, layout);\n";

    ofs << json_str;
    ofs << "</script>" << endl;

    delete[] x;
}

void Stats::statRaw(const char* seqstr, const char* qualstr, int len, int from, bool countRead) {
    mLengthSum += (len - from);
    if(mBufLen < len) {
        extendBuffer(max(len + 100, (int)(len * 1.5)));
    }
    // statRead counts the 5-mer ending at i iff i >= 4 and bases i-4..i are all A/C/G/T; pre-roll the
    // (up to 4) bases before `from` so the run counter sees the same window
    int run = 0;
    unsigned kmer = 0;
    for(int i=max(0, from - 4); i<from; i++) {
        int val = base2val(seqstr[i]);
        run = val < 0 ? 0 : run + 1;
        kmer = ((kmer << 2) | (unsigned)(val & 3)) & 0x3FF;
    }
    for(int i=from; i<len; i++) {
        char base = seqstr[i];
        char qual = qualstr[i];
        char b = base & 0x07;
        mQualHistSplit[i & 3][qual]++;
        mCycleBaseContents[b][i]++;
        mCycleBaseQual[b][i] += (qual-33);
        int val = base2val(base);
        run = val < 0 ? 0 : run + 1;
        kmer = ((kmer << 2) | (unsigned)(val & 3)) & 0x3FF;
        if(run >= 5)
            mKmer[kmer]++;
    }
    if(countRead)
        mReads++;
}

static inline long deltaAt(long** arr, int bufLen, int b, int c) {
    return c < bufLen ? arr[b][c] : 0;
}

Stats* Stats::combineDelta(Stats* pre, Stats* extra, Stats* corr) {
    pre->summarize();
    pre->foldQualHist(); extra->foldQualHist(); corr->foldQualHist();
    int L = max(pre->mBufLen, max(extra->mBufLen, corr->mBufLen));
    int cycles = L;
    for(int c=0; c<L; c++) {
        long t = 0;
        for(int b=0; b<8; b++)
            t += deltaAt(pre->mCycleBaseContents, pre->mBufLen, b, c) + deltaAt(extra->mCycleBaseContents, extra->mBufLen, b, c)
               - deltaAt(corr->mCycleBaseContents, corr->mBufLen, b, c);
        if(t < 0)
            error_exit("delta statistics inconsistency (negative cycle count)");
        if(t == 0) { cycles = c; break; }
    }
    for(int c=cycles; c<L; c++)
        for(int b=0; b<8; b++) {
            long v1 = deltaAt(pre->mCycleBaseContents, pre->mBufLen, b, c) + deltaAt(extra->mCycleBaseContents, extra->mBufLen, b, c) - deltaAt(corr->mCycleBaseContents, corr->mBufLen, b, c);
            long v2 = deltaAt(pre->mCycleBaseQual, pre->mBufLen, b, c) + deltaAt(extra->mCycleBaseQual, extra->mBufLen, b, c) - deltaAt(corr->mCycleBaseQual, corr->mBufLen, b, c);
            if(v1 != 0 || v2 != 0)
                error_exit("delta statistics inconsistency (non-contiguous cycles)");
        }
    // same construction as merge(): buffer = number of post-filter cycles, margin 0
    Stats* s = new Stats(pre->mOptions, pre->mIsRead2, cycles, 0);
    for(int b=0; b<8; b++)
        for(int c=0; c<cycles; c++) {
            s->mCycleBaseContents[b][c] = deltaAt(pre->mCycleBaseContents, pre->mBufLen, b, c) + deltaAt(extra->mCycleBaseContents, extra->mBufLen, b, c) - deltaAt(corr->mCycleBaseContents, corr->mBufLen, b, c);
            s->mCycleBaseQual[b][c] = deltaAt(pre->mCycleBaseQual, pre->mBufLen, b, c) + deltaAt(extra->mCycleBaseQual, extra->mBufLen, b, c) - deltaAt(corr->mCycleBaseQual, corr->mBufLen, b, c);
            if(s->mCycleBaseContents[b][c] < 0)
                error_exit("delta statistics inconsistency (negative base count)");
        }
    s->mReads = pre->mReads + extra->mReads - corr->mReads;
    s->mLengthSum = pre->mLengthSum + extra->mLengthSum - corr->mLengthSum;
    for(int i=0; i<s->mKmerBufLen; i++) {
        s->mKmer[i] = pre->mKmer[i] + extra->mKmer[i] - corr->mKmer[i];
        if(s->mKmer[i] < 0) error_exit("delta statistics inconsistency (negative kmer count)");
    }
    for(int q=0; q<128; q++) {
        s->mBaseQualHistogram[q] = pre->mBaseQualHistogram[q] + extra->mBaseQualHistogram[q] - corr->mBaseQualHistogram[q];
        if(s->mBaseQualHistogram[q] < 0) error_exit("delta statistics inconsistency (negative histogram)");
    }
    if(s->mReads < 0 || s->mLengthSum < 0)
        error_exit("delta statistics inconsistency (reads/length)");
    s->summarize();
    return s;
}

Stats* Stats::mergeFullBuffer(vector<Stats*>& list) {
    if(list.size() == 0)
        return NULL;
    int bufLen = 1;
    for(size_t t=0; t<list.size(); t++) {
        list[t]->foldQualHist();
        bufLen = max(bufLen, list[t]->mBufLen);
    }
    Stats* s = new Stats(list[0]->mOptions, list[0]->mIsRead2, bufLen, 0);
    for(size_t t=0; t<list.size(); t++) {
        Stats* x = list[t];
        s->mReads += x->mReads;
        s->mLengthSum += x->mLengthSum;
        for(int b=0; b<8; b++)
            for(int j=0; j<x->mBufLen; j++) {
                s->mCycleBaseContents[b][j] += x->mCycleBaseContents[b][j];
                s->mCycleBaseQual[b][j] += x->mCycleBaseQual[b][j];
            }
        for(int i=0; i<s->mKmerBufLen; i++)
            s->mKmer[i] += x->mKmer[i];
        for(int q=0; q<128; q++)
            s->mBaseQualHistogram[q] += x->mBaseQualHistogram[q];
    }
    return s;
}

Stats* Stats::merge(vector<Stats*>& list) {
    if(list.size() == 0)
        return NULL;

    //get the most long cycles
    int cycles = 0;
    for(int t=0; t<list.size(); t++) {
        list[t]->summarize();
        cycles = max(cycles, list[t]->getCycles());
    }

    Stats* s = new Stats(list[0]->mOptions, list[0]->mIsRead2, cycles, 0);

    // init overrepresented seq maps
    map<string, long>::iterator iter;

    // merge read number and length sum
    for(int t=0; t<list.size(); t++) {
        s->mReads += list[t]->mReads;
        s->mLengthSum += list[t]->mLengthSum;
    }

    // merge per cycle counting for different bases
    // Loop reordered to i->j->t for better temporal locality:
    // keeps destination s->mCycle*[i][j] in register across the inner t loop
    for(int i=0; i<8; i++){
        for(int j=0; j<cycles; j++) {
            for(int t=0; t<list.size(); t++) {
                if(j < list[t]->getCycles()) {
                    s->mCycleBaseContents[i][j] += list[t]->mCycleBaseContents[i][j];
                    s->mCycleBaseQual[i][j] += list[t]->mCycleBaseQual[i][j];
                }
            }
        }
    }

    // Total base/quality cycle arrays are derived by summarize() after merge.

    // merge kMer (i->t order for destination locality)
    for(int i=0; i<s->mKmerBufLen; i++) {
        for(int t=0; t<list.size(); t++) {
            s->mKmer[i] += list[t]->mKmer[i];
        }
    }

    // merge base/read qual histogram (i->t order)
    for(int t=0; t<list.size(); t++)
        list[t]->foldQualHist();
    for(int i=0; i<128; i++) {
        for(int t=0; t<list.size(); t++) {
            s->mBaseQualHistogram[i] += list[t]->mBaseQualHistogram[i];
        }
    }

    // merge over rep seq
    for(int t=0; t<list.size(); t++) {
        for(iter = s->mOverRepSeq.begin(); iter != s->mOverRepSeq.end(); iter++) {
            string seq = iter->first;
            s->mOverRepSeq[seq] += list[t]->mOverRepSeq[seq];
            if(s->mIsRead2 != list[t]->mIsRead2 || list[t]->mOverRepSeqDist[seq] == NULL)
                cerr << t <<seq<< ":" << (s->mIsRead2?2:1 ) << "," << (list[t]->mIsRead2?2:1 ) <<endl;
            for(int i=0; i<s->mEvaluatedSeqLen; i++) {
                s->mOverRepSeqDist[seq][i] += list[t]->mOverRepSeqDist[seq][i];
            }
        }
    }

    s->summarize();

    return s;
}

void Stats::initOverRepSeq() {
    map<string, long> overRepSeq;
    if(mIsRead2)
        overRepSeq = mOptions->overRepSeqs2;
    else
        overRepSeq = mOptions->overRepSeqs1;

    map<string, long>::iterator iter;
    for(iter = overRepSeq.begin(); iter!=overRepSeq.end(); iter++) {
        string seq = iter->first;
        mOverRepSeq[seq] = 0;
        long* distBuf = new long[mEvaluatedSeqLen];
        memset(distBuf, 0, sizeof(long)*mEvaluatedSeqLen);
        mOverRepSeqDist[seq] = distBuf;
    }
}

void Stats::deleteOverRepSeqDist() {
    map<string, long>::iterator iter;
    for(iter = mOverRepSeq.begin(); iter!=mOverRepSeq.end(); iter++) {
        string seq = iter->first;
        delete mOverRepSeqDist[seq];
        mOverRepSeqDist[seq] = NULL;
    }
}

