// fastinflate: see fastinflate.h. Candidate code for fastp (not baseline).
// I1 (2026-11-14): this file is the E1/E2 decoder (experiments/2026-11-14-E1-q1-s2b/src/fastinflate.cpp)
// plus a "fast section" inside the Huffman-block loop. Everything else is unchanged. The original
// loop (the "reference loop" below) still defines the behaviour: the fast section only skips ahead
// from one of the reference loop's checkpoints to a later one, through a stretch where the reference
// loop would have met no exit condition, and then rebuilds the exact register state the reference loop
// would hold there. See the comment at FAST SECTION for the argument.
// Decode-loop design follows the techniques published in libdeflate (MIT, E. Biggers): table entries
// that carry codeword+extra-bit counts so a single shift consumes both, up to three literals per
// bit-buffer refill, preloading the next literal/length entry before the match copy, and word-at-a-
// time match copies with bounded overshoot. Written from scratch as a resumable streaming decoder.
#include "fastinflate.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <libdeflate.h>
#if defined(__APPLE__)
#include <fcntl.h>
#include <unistd.h>
#endif
#ifdef FI_STATS
unsigned long long fi_st[16];
#define ST(i, v) (fi_st[i] += (v))
#else
#define ST(i, v)
#endif

namespace {

// Table entry (32 bits):
//   bits 0-7   bits to consume: codeword length (+ extra bits for length/distance entries);
//              for a subtable pointer, the root-table bits
//   bits 8-11  codeword length (shift that reaches the extra bits); subtable index bits for pointers
//   bit 13     end of block           bit 14  subtable pointer     bit 15  exceptional (13/14/invalid)
//   bits 16-30 value: literal byte, length or distance base, subtable start
//   bit 31     literal
const uint32_t F_LIT = 0x80000000u, F_EXC = 0x8000u, F_SUB = 0x4000u, F_EOB = 0x2000u;

const uint16_t LBASE[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
const uint8_t LEXT[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
const uint16_t DBASE[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
const uint8_t DEXT[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};

const unsigned LL_ROOT = 11, D_ROOT = 8, CL_ROOT = 7;
const uint64_t LL_MASK = (1u << LL_ROOT) - 1, D_MASK = (1u << D_ROOT) - 1;
const size_t LL_SIZE = 2048 + 288 * 16, D_SIZE = 256 + 32 * 128, CL_SIZE = 128;
#ifndef FI_INBUF
#define FI_INBUF (1 << 22)   // tests build with tiny values to exercise refill/resume at every alignment
#endif
const size_t INBUF = FI_INBUF, PAD = 64, HIST = 32768;
const size_t SLACK = 320;          // >= 3 literals + 258-byte match + 40-byte copy overshoot

// ---- I1 fast-section table -------------------------------------------------------------------
// t2 is indexed by the next T_BITS input bits and is derived from `ll` (root part) and `dt` (root
// part). A non-zero ("generic") entry describes, in one lookup, up to T_MAXLIT literals followed by
// an optional complete match, when every codeword involved and the length's extra bits lie inside
// the index (the distance's extra bits need not):
//   bits 0-5    bits to consume: all codewords + length extra bits + distance extra bits (<= 25)
//   bits 8-11   bit offset of the distance extra bits (== bits 0-5 when there is no match)
//   bits 12-13  number of literals (0..2)
//   bit  14     T_GEN (entry is generic)
//   bits 16-31  the literals, first one lowest
//   bits 32-40  match length (0: no match)
//   bits 48-62  distance base (0: no match)
// Each literal is a root literal of `ll` (codeword <= LL_ROOT bits). Entry 0: the next symbol is
// resolved through `ll` / `dt` (length whose match does not fit, subtable, end of block, invalid).
#ifndef FI_T_BITS
#define FI_T_BITS 12               // LL_ROOT <= T_BITS <= 12
#endif
#ifndef FI_T_MAXLIT
#define FI_T_MAXLIT 2              // 1 or 2
#endif
#ifndef FI_T_LM
#define FI_T_LM 1                  // allow literal(s) + match in one entry
#endif
const unsigned T_BITS = FI_T_BITS;
const uint64_t T_MASK = (1u << T_BITS) - 1;
const uint64_t T_GEN = 1ull << 14;
// One fast iteration decodes one t2 entry (<= 2 literals + 258-byte match, <= 25 bits) or one symbol
// through `ll`/`dt` (<= 258 bytes, <= 48 bits), and writes at most 2 + 258 + 31 bytes past `out`.
const size_t FAST_OUT = 300;       // iteration starts with out <= outLim - FAST_OUT
const ptrdiff_t FAST_IN = 64;      // iteration starts with in <= in_end - FAST_IN  (48 + 6, rounded up)

inline uint64_t le64(const uint8_t* p) { uint64_t v; memcpy(&v, p, 8); return v; }
inline void cp8(unsigned char* d, const unsigned char* s) { uint64_t v; memcpy(&v, s, 8); memcpy(d, &v, 8); }
inline void st8(unsigned char* d, uint64_t v) { memcpy(d, &v, 8); }
inline void cp16(unsigned char* d, const unsigned char* s) { unsigned char t[16]; memcpy(t, s, 16); memcpy(d, t, 16); }
inline unsigned rev_bits(unsigned code, unsigned len) {
    unsigned r = 0; for (unsigned i = 0; i < len; i++) { r = (r << 1) | (code & 1); code >>= 1; } return r;
}
// extra bits of a length/distance entry from the bit buffer saved before the entry was consumed
inline unsigned extra_of(uint64_t saved, uint32_t e) {
    return (unsigned)((saved & ((1ull << (e & 0xff)) - 1)) >> ((e >> 8) & 0xf));
}

inline uint32_t e_lit(unsigned s, unsigned cw) { return F_LIT | (s << 16) | cw; }
inline uint32_t e_val(unsigned base, unsigned extra, unsigned cw) { return (base << 16) | (cw << 8) | (cw + extra); }
inline uint32_t e_bad(unsigned cw) { return F_EXC | cw; }
inline uint32_t ll_entry(unsigned s, unsigned cw) {
    if (s < 256) return e_lit(s, cw);
    if (s == 256) return F_EXC | F_EOB | cw;
    if (s >= 286) return e_bad(cw);
    return e_val(LBASE[s - 257], LEXT[s - 257], cw);
}
inline uint32_t d_entry(unsigned s, unsigned cw) {
    if (s >= 30) return e_bad(cw);
    return e_val(DBASE[s], DEXT[s], cw);
}
inline uint32_t cl_entry(unsigned s, unsigned cw) { return (s << 16) | cw; }

// Canonical-Huffman decode table (LSB-first codes). Rejects over-subscribed sets and incomplete sets
// except a single code of length 1, and an empty set only when allowEmpty (zlib's rules).
template <typename F>
bool build_table(uint32_t* tab, size_t tabSize, const uint8_t* lens, unsigned nsym, unsigned root, F entryOf, bool allowEmpty) {
    unsigned count[16] = {0};
    for (unsigned s = 0; s < nsym; s++) count[lens[s]]++;
    count[0] = 0;
    unsigned maxlen = 0; for (unsigned l = 1; l <= 15; l++) if (count[l]) maxlen = l;
    for (size_t i = 0; i < ((size_t)1 << root); i++) tab[i] = e_bad(1);
    if (maxlen == 0) return allowEmpty;
    int left = 1;
    for (unsigned l = 1; l <= 15; l++) { left <<= 1; left -= (int)count[l]; if (left < 0) return false; }
    if (left > 0 && !(maxlen == 1 && count[1] == 1)) return false;
    unsigned next[16] = {0};
    { unsigned code = 0; for (unsigned l = 1; l <= 15; l++) { code = (code + count[l - 1]) << 1; next[l] = code; } }
    const unsigned subBits = maxlen > root ? maxlen - root : 0;
    size_t subNext = (size_t)1 << root;
    uint32_t subOf[2048];                   // root index -> subtable start (0 = none)
    for (unsigned i = 0; i < (1u << root); i++) subOf[i] = 0;
    for (unsigned s = 0; s < nsym; s++) {
        const unsigned l = lens[s]; if (!l) continue;
        const unsigned r = rev_bits(next[l]++, l);
        if (l <= root) {
            const uint32_t e = entryOf(s, l);
            for (unsigned i = r; i < (1u << root); i += (1u << l)) tab[i] = e;
        } else {
            const unsigned ri = r & ((1u << root) - 1);
            if (!subOf[ri]) {
                if (subNext + ((size_t)1 << subBits) > tabSize) return false;
                subOf[ri] = (uint32_t)subNext;
                tab[ri] = F_EXC | F_SUB | ((uint32_t)subNext << 16) | (subBits << 8) | root;
                for (size_t i = 0; i < ((size_t)1 << subBits); i++) tab[subNext + i] = e_bad(1);
                subNext += (size_t)1 << subBits;
            }
            const unsigned rest = r >> root, rl = l - root;
            const uint32_t e = entryOf(s, rl);
            for (unsigned i = rest; i < (1u << subBits); i += (1u << rl)) tab[subOf[ri] + i] = e;
        }
    }
    return true;
}

}  // namespace

struct FastInflate {
    FILE* f;
    uint8_t* inbuf; size_t incap; const uint8_t* in_next; const uint8_t* in_end; bool in_eof; size_t consumed;
    uint64_t bitbuf; unsigned bitsleft;       // exact bit count outside the fast loop
    enum { S_HEADER, S_BLOCKHDR, S_STORED, S_HUFF, S_TRAILER, S_DONE } st;
    bool final_block; uint32_t stored_left;
    uint32_t ll[LL_SIZE], dt[D_SIZE], cl[CL_SIZE];
    uint64_t t2[1u << T_BITS];                // I1 fast-section table (derived from ll and dt)
    uint64_t t4r[1u << T_BITS];               // T4 scratch: suffix tables of build_t2_fast
    uint64_t t4d[1u << T_BITS];               // T4 scratch: distance parts of build_t2_fast
    unsigned char scratch[96];                // I1: source/target of the dummy copy of match-less entries
    uint8_t litLen[256];                      // codeword length of each literal in the current block
    uint32_t crc, isize;
    uint8_t hist[HIST]; size_t histLen;
    const char* err;
    bool started;  // at least one member header parsed
    bool ioerr;
    unsigned long long memberOut;  // bytes of the current member produced before this call
};

static void fill_input(FastInflate* d) {
    // move the unread tail (plus up to 8 already-read bytes, so byte positions derived from the bit
    // buffer stay inside the buffer) to the front and append more input; PAD zero bytes follow in_end
    if (d->in_eof) return;
    size_t back = (size_t)(d->in_next - d->inbuf); if (back > 8) back = 8;
    const uint8_t* from = d->in_next - back;
    size_t rem = d->in_end - from;
    if (from != d->inbuf) memmove(d->inbuf, from, rem);
    d->in_next = d->inbuf + back; d->in_end = d->inbuf + rem;
    size_t want = d->incap - rem;
#if defined(__APPLE__)
    // F11: ask the kernel to start reading the next FI_RA bytes asynchronously, so a slow device period does not
    // stall this blocking fread (I/O timing only: the bytes read are unchanged). Opt-in (FASTP_RA=1): on AC it
    // cost 0.44 CPU-s of fcntl on DRR013828 and did not remove the stall, which came from the write side (AQ fix).
    {
        static const bool ra_off = getenv("FASTP_RA") == nullptr;
        if (!ra_off && want) {
            const off_t pos = ftello(d->f);
            if (pos >= 0) {
                struct radvisory ra; ra.ra_offset = pos + (off_t)want; ra.ra_count = 64 << 20;
                fcntl(fileno(d->f), F_RDADVISE, &ra);
            }
        }
    }
#endif
    size_t n = want ? fread(d->inbuf + rem, 1, want, d->f) : 0;
    d->consumed += n;
    d->in_end += n;
    if (ferror(d->f)) d->ioerr = true;
    if (n < want || feof(d->f)) d->in_eof = true;
    memset((uint8_t*)d->in_end, 0, PAD);
}

static inline void refill(FastInflate* d) {
    d->bitbuf |= le64(d->in_next) << d->bitsleft;
    unsigned nb = (63 - d->bitsleft) >> 3;
    d->in_next += nb; d->bitsleft += nb * 8;
}
// first byte with unconsumed bits
static inline const uint8_t* real_pos(FastInflate* d) { return d->in_next - (d->bitsleft >> 3); }
static inline bool overrun(FastInflate* d) { return real_pos(d) > d->in_end; }

static inline void ensure(FastInflate* d) {
    // >= 32 bytes of real lookahead unless at EOF (then PAD zero bytes follow in_end)
    if (d->in_end - d->in_next < 32 && !d->in_eof) fill_input(d);
}

static inline uint32_t getbits(FastInflate* d, unsigned n) {   // n <= 32, slow path
    if (d->bitsleft < n) refill(d);
    uint32_t v = (uint32_t)(d->bitbuf & ((1ull << n) - 1));
    d->bitbuf >>= n; d->bitsleft -= n;
    return v;
}

// one header byte, folded into the running header CRC32 (for FHCRC)
static inline unsigned hbyte(FastInflate* d, uint32_t* hc) {
    uint8_t b = (uint8_t)getbits(d, 8);
    *hc = libdeflate_crc32(*hc, &b, 1);
    return b;
}

static bool read_gzip_header(FastInflate* d) {
    ensure(d);
    unsigned drop = d->bitsleft & 7; d->bitbuf >>= drop; d->bitsleft -= drop;
    uint32_t hc = 0;
    unsigned id1 = hbyte(d, &hc);
    unsigned id2 = hbyte(d, &hc);
    if (id1 != 0x1f || id2 != 0x8b) { d->err = "invalid gzip header"; return false; }
    if (hbyte(d, &hc) != 8) { d->err = "unsupported gzip method"; return false; }
    unsigned flg = hbyte(d, &hc);
    for (int i = 0; i < 6; i++) hbyte(d, &hc);  // mtime, xfl, os
    // reserved flag bits (0xe0) are ignored, as ISA-L (the baseline decoder) does; zlib would reject them
    if (flg & 4) {
        ensure(d);
        unsigned lo8 = hbyte(d, &hc);
        unsigned hi8 = hbyte(d, &hc);
        unsigned xlen = lo8 | (hi8 << 8);
        for (unsigned i = 0; i < xlen; i++) { ensure(d); hbyte(d, &hc); if (overrun(d)) return false; }
    }
    if (flg & 8) { for (;;) { ensure(d); if (hbyte(d, &hc) == 0) break; if (overrun(d)) return false; } }
    if (flg & 16) { for (;;) { ensure(d); if (hbyte(d, &hc) == 0) break; if (overrun(d)) return false; } }
    if (flg & 2) {
        ensure(d);
        unsigned want = getbits(d, 16);
        if (overrun(d)) return false;
        if (want != (hc & 0xffff)) { d->err = "header crc mismatch"; return false; }
    }
    if (overrun(d)) return false;
    d->crc = 0; d->isize = 0; d->st = FastInflate::S_BLOCKHDR; d->started = true;
    return true;
}

// I1: derive the fast-section table from the root parts of d->ll and d->dt (format above).
// A symbol is taken into an entry only when all of its codeword bits (and, for a length, its extra
// bits) lie inside the index bits that remain, so a generic entry decodes exactly the symbols the
// reference loop would decode one at a time from the same bits.
static void build_t2(FastInflate* d) {
    const uint32_t* const ll = d->ll; const uint32_t* const dt = d->dt;
    uint64_t* const t = d->t2;
    for (unsigned i = 0; i < (1u << T_BITS); i++) {
        unsigned pos = 0, nlit = 0; uint64_t lits = 0, r = 0;
        for (;;) {
            const uint32_t e1 = ll[(i >> pos) & LL_MASK];
            if ((int32_t)e1 < 0) {                               // root literal
                const unsigned l = e1 & 0xff;
                if (nlit >= FI_T_MAXLIT || pos + l > T_BITS) break;
                lits |= (uint64_t)((e1 >> 16) & 0xff) << (8 * nlit); nlit++; pos += l;
                if (pos >= T_BITS) break;
                continue;
            }
            if (e1 & F_EXC) break;                               // end of block, invalid, subtable
            if (nlit && !FI_T_LM) break;
            const unsigned cw = (e1 >> 8) & 0xf, tot1 = e1 & 0xff;   // root length: codeword, codeword + extra
            if (pos + tot1 >= T_BITS) break;
            const unsigned len = (e1 >> 16) + (((i >> pos) & ((1u << tot1) - 1)) >> cw);
            const unsigned p2 = pos + tot1;
            const uint32_t de = dt[(i >> p2) & D_MASK];
            if (de & F_EXC) break;                               // invalid or subtable distance
            const unsigned dcw = (de >> 8) & 0xf;
            if (p2 + dcw > T_BITS) break;
            r = T_GEN | (uint64_t)(p2 + (de & 0xff)) | ((uint64_t)(p2 + dcw) << 8) | ((uint64_t)nlit << 12)
                | (lits << 16) | ((uint64_t)len << 32) | ((uint64_t)(de >> 16) << 48);
            nlit = 0;
            break;
        }
        if (nlit) r = T_GEN | pos | ((uint64_t)pos << 8) | ((uint64_t)nlit << 12) | (lits << 16);
        t[i] = r;
    }
}

// T4 (exact): the same t2 as build_t2(), built per root codeword instead of per index.
// build_t2() decodes index i from its lowest bits. If the first symbol is a root literal of codeword
// length l (always <= LL_ROOT < T_BITS, so it always fits), every later step reads only i >> l, which
// has 12 - l bits, and the entry is the literal plus the decoding of i >> l with 12 - l bits available
// and one literal already taken. That remainder depends on l only, not on the literal, so it is built
// once per length (t4_suffix) and shared by all literals of that length. If the first symbol is a root
// length, the entry is the match decoded from i directly (t4_match). Every other first symbol
// (end of block, invalid, subtable pointer) gives 0, as in build_t2(). Field values are relative to
// the position where the part starts and are moved by plain addition (no field can carry: consumed
// bits <= 25, distance-extra offset <= 12, literal count <= 2).
static_assert(T_BITS == 12 && FI_T_MAXLIT == 2 && FI_T_LM == 1 && LL_ROOT == 11, "build_t2_fast assumes the I1 defaults");

// Distance part, memoized per number of available bits k (1..11): Dk[y] for y < 2^k is the
// distance entry dt[y & D_MASK] as build_t2() takes it when k bits remain after the length and its
// extra bits (0 when build_t2() would stop: exceptional entry, or codeword longer than k).
struct T4Dist {
    uint64_t* base; bool have[T_BITS];
    const uint64_t* get(const uint32_t* dt, unsigned k) {
        uint64_t* const D = base + ((1u << T_BITS) - (1u << (T_BITS + 1 - (T_BITS - k))));
        if (!have[k]) {
            for (unsigned y = 0; y < (1u << k); y++) {
                const uint32_t de = dt[y & D_MASK];
                const unsigned dcw = (de >> 8) & 0xf;
                D[y] = ((de & F_EXC) || dcw > k) ? 0
                     : T_GEN | (uint64_t)(de & 0xff) | ((uint64_t)dcw << 8) | ((uint64_t)(de >> 16) << 48);
            }
            have[k] = true;
        }
        return D;
    }
};

// Match starting at bit 0 of x with k bits available, as build_t2() decodes it from a root length
// entry e (not literal, not exceptional); 0 when build_t2() would stop instead.
static inline uint64_t t4_match(const uint32_t* dt, T4Dist& dd, uint32_t e, unsigned x, unsigned k) {
    const unsigned cw = (e >> 8) & 0xf, tot1 = e & 0xff;
    if (tot1 >= k) return 0;
    const uint64_t dv = dd.get(dt, k - tot1)[x >> tot1];
    if (!dv) return 0;
    const unsigned len = (e >> 16) + ((x & ((1u << tot1) - 1)) >> cw);
    return (dv + (tot1 | ((uint64_t)tot1 << 8))) | ((uint64_t)len << 32);
}

// R[j], j < 2^(12-l): the entry for every index whose first symbol is a root literal of length l and
// whose remaining bits are j, without that literal's value (bits 16-23 left 0 for the caller).
static void t4_suffix(const uint32_t* ll, const uint32_t* dt, T4Dist& dd, unsigned l, uint64_t* R) {
    const unsigned K = T_BITS - l;
    const uint64_t add = (uint64_t)l | ((uint64_t)l << 8) | (1ull << 12);   // first literal: bits, count
    for (unsigned j = 0; j < (1u << K); j++) {
        const uint32_t e2 = ll[j];                                // j < 2^K <= 2^11: no mask needed
        uint64_t r = T_GEN;                                       // the first literal alone
        if ((int32_t)e2 < 0) {                                    // second root literal
            const unsigned l2 = e2 & 0xff;
            if (l2 <= K) {
                const uint64_t lit2 = (uint64_t)((e2 >> 16) & 0xff) << 24;
                r = T_GEN | l2 | ((uint64_t)l2 << 8) | (1ull << 12) | lit2;
                if (l2 < K) {
                    const uint32_t e3 = ll[j >> l2];
                    if ((int32_t)e3 >= 0 && !(e3 & F_EXC)) {      // a third literal stops (two is the maximum)
                        const uint64_t m = t4_match(dt, dd, e3, j >> l2, K - l2);
                        if (m) r = (m + (l2 | ((uint64_t)l2 << 8))) | (1ull << 12) | lit2;
                    }
                }
            }
        } else if (!(e2 & F_EXC)) {                               // length after the first literal
            const uint64_t m = t4_match(dt, dd, e2, j, K);
            if (m) r = m;
        }
        R[j] = r + add;
    }
}

static void build_t2_fast(FastInflate* d, const uint8_t* lens, unsigned nsym) {
    const uint32_t* const ll = d->ll; const uint32_t* const dt = d->dt;
    uint64_t* const t = d->t2;
    memset(t, 0, sizeof(d->t2));
    unsigned count[16] = {0};
    for (unsigned s = 0; s < nsym; s++) count[lens[s]]++;
    count[0] = 0;
    unsigned next[16] = {0};
    { unsigned code = 0; for (unsigned l = 1; l <= 15; l++) { code = (code + count[l - 1]) << 1; next[l] = code; } }
    bool have[LL_ROOT + 1] = {false};
    T4Dist dd = {d->t4d, {false}};
    for (unsigned s = 0; s < nsym; s++) {                         // the canonical codes of build_table()
        const unsigned l = lens[s]; if (!l) continue;
        const unsigned code = next[l]++;
        if (l > LL_ROOT) continue;                                // root entry is a subtable pointer: 0
        const unsigned r = rev_bits(code, l);
        const uint32_t e = ll[r];
        const unsigned n = 1u << (T_BITS - l);
        if ((int32_t)e < 0) {                                     // root literal
            uint64_t* const R = d->t4r + ((1u << T_BITS) - (1u << (T_BITS + 1 - l)));
            if (!have[l]) { t4_suffix(ll, dt, dd, l, R); have[l] = true; }
            const uint64_t lit = (uint64_t)((e >> 16) & 0xff) << 16;
            for (unsigned j = 0; j < n; j++) t[r | (j << l)] = R[j] | lit;
        } else if (!(e & F_EXC)) {                                // root length: codeword l, then extra bits
            const unsigned tot1 = e & 0xff, extra = tot1 - l, base = e >> 16;
            if (tot1 >= T_BITS) continue;
            const uint64_t* const D = dd.get(dt, T_BITS - tot1);
            const uint64_t pos = tot1 | ((uint64_t)tot1 << 8);
            for (unsigned y = 0; y < (1u << (T_BITS - tot1)); y++) {   // index = r | (x | y << extra) << l
                const uint64_t dv = D[y];
                if (!dv) continue;                                    // stays 0
                for (unsigned x = 0; x < (1u << extra); x++)
                    t[r | ((x | (y << extra)) << l)] = (dv + pos) | ((uint64_t)(base + x) << 32);
            }
        }                                                         // end of block or invalid: 0
    }
}

#ifdef FI_T2CHECK
#include <stdio.h>
unsigned long long fi_t2_checked;
static void build_t2_checked(FastInflate* d, const uint8_t* lens, unsigned nsym) {
    static thread_local uint64_t ref[1u << T_BITS];
    build_t2(d); memcpy(ref, d->t2, sizeof ref);
    memset(d->t2, 0xa5, sizeof d->t2);
    build_t2_fast(d, lens, nsym);
    if (memcmp(ref, d->t2, sizeof ref)) {
        for (unsigned i = 0; i < (1u << T_BITS); i++) if (ref[i] != d->t2[i]) { fprintf(stderr, "T2 MISMATCH i=%u ref=%016llx fast=%016llx\n", i, (unsigned long long)ref[i], (unsigned long long)d->t2[i]); break; }
        abort();
    }
    fi_t2_checked++;
}
#define BUILD_T2(d, lens, nsym) build_t2_checked(d, lens, nsym)
#elif defined(FI_T2_ORIG)
#define BUILD_T2(d, lens, nsym) build_t2(d)
#else
#define BUILD_T2(d, lens, nsym) build_t2_fast(d, lens, nsym)
#endif

// I1: match copy for the fast section. Writes at most 31 bytes past dst + len.
static inline void fi_copy(unsigned char* dst, const unsigned char* src, size_t len, size_t dist) {
    unsigned char* const end = dst + len;
    if (__builtin_expect(dist - 1 >= 15, 1)) {       // dist >= 16 (or the dummy copy, dist == 0)
        cp16(dst, src); cp16(dst + 16, src + 16);
        if (__builtin_expect(len > 32, 0)) {
            dst += 32; src += 32;
            do { cp16(dst, src); dst += 16; src += 16; } while (dst < end);
        }
    } else if (dist >= 8) {
        do { cp8(dst, src); dst += 8; src += 8; } while (dst < end);
    } else if (dist == 1) {
        const uint64_t v = 0x0101010101010101ull * src[0];
        do { st8(dst, v); dst += 8; } while (dst < end);
    } else {
        // each 8-byte copy produces `dist` correct bytes (dist in 2..7)
        do { cp8(dst, src); src += dist; dst += dist; } while (dst < end);
    }
}

static void build_fixed(FastInflate* d) {
    uint8_t lens[320];
    for (int i = 0; i < 144; i++) lens[i] = 8;
    for (int i = 144; i < 256; i++) lens[i] = 9;
    for (int i = 256; i < 280; i++) lens[i] = 7;
    for (int i = 280; i < 288; i++) lens[i] = 8;
    for (int i = 0; i < 32; i++) lens[288 + i] = 5;
    build_table(d->ll, LL_SIZE, lens, 288, LL_ROOT, ll_entry, false);
    build_table(d->dt, D_SIZE, lens + 288, 32, D_ROOT, d_entry, false);
    memcpy(d->litLen, lens, 256);
    BUILD_T2(d, lens, 288);
}

static bool read_dynamic(FastInflate* d) {
    ensure(d);
    unsigned hlit = getbits(d, 5) + 257, hdist = getbits(d, 5) + 1, hclen = getbits(d, 4) + 4;
    if (hlit > 286 || hdist > 30) { d->err = "too many length or distance symbols"; return false; }
    static const uint8_t ord[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
    uint8_t cll[19] = {0};
    for (unsigned i = 0; i < hclen; i++) { ensure(d); cll[ord[i]] = (uint8_t)getbits(d, 3); }
    {   // code-length code must be complete (zlib rejects incomplete code-length codes)
        unsigned count[8] = {0}; for (int i = 0; i < 19; i++) count[cll[i]]++; count[0] = 0;
        int left = 1; unsigned mx = 0;
        for (unsigned l = 1; l <= 7; l++) { left <<= 1; left -= (int)count[l]; if (left < 0) { d->err = "invalid code lengths set"; return false; } if (count[l]) mx = l; }
        if (mx == 0 || left > 0) { d->err = "invalid code lengths set"; return false; }
    }
    if (!build_table(d->cl, CL_SIZE, cll, 19, CL_ROOT, cl_entry, false)) { d->err = "invalid code lengths set"; return false; }
    uint8_t lens[320]; unsigned n = 0, total = hlit + hdist;
    while (n < total) {
        ensure(d);
        if (d->in_next > d->in_end + 16) return false;   // truncated: stay inside the zero PAD (caller sees overrun)
        if (d->bitsleft < 32) refill(d);
        uint32_t e = d->cl[d->bitbuf & 127];
        d->bitbuf >>= (e & 0xff); d->bitsleft -= (e & 0xff);
        unsigned sym = (e >> 16) & 0x7fff;
        if (sym < 16) { lens[n++] = (uint8_t)sym; continue; }
        unsigned rep; uint8_t val = 0;
        if (sym == 16) { if (n == 0) { d->err = "invalid bit length repeat"; return false; } val = lens[n - 1]; rep = 3 + getbits(d, 2); }
        else if (sym == 17) rep = 3 + getbits(d, 3);
        else rep = 11 + getbits(d, 7);
        if (n + rep > total) { d->err = "invalid bit length repeat"; return false; }
        while (rep--) lens[n++] = val;
    }
    if (overrun(d)) return false;
    if (lens[256] == 0) { d->err = "invalid code -- missing end-of-block"; return false; }
    if (!build_table(d->ll, LL_SIZE, lens, hlit, LL_ROOT, ll_entry, false)) { d->err = "invalid literal/lengths set"; return false; }
    if (!build_table(d->dt, D_SIZE, lens + hlit, hdist, D_ROOT, d_entry, true)) { d->err = "invalid distances set"; return false; }
    memcpy(d->litLen, lens, 256);      // hlit >= 257: all 256 literal lengths are present
    BUILD_T2(d, lens, hlit);
    return true;
}

FastInflate* fi_new(FILE* f, const unsigned char* pre, size_t preLen) {
    FastInflate* d = (FastInflate*)calloc(1, sizeof(FastInflate));
    d->f = f;
    size_t cap = INBUF; if (preLen > cap) cap = preLen;
    d->incap = cap;
    d->inbuf = (uint8_t*)malloc(cap + PAD);
    if (preLen) memcpy(d->inbuf, pre, preLen);
    d->consumed = preLen;
    d->in_next = d->inbuf; d->in_end = d->inbuf + preLen; d->in_eof = false;
    memset(d->inbuf + preLen, 0, PAD);
    d->st = FastInflate::S_HEADER;
    fill_input(d);
    return d;
}
void fi_free(FastInflate* d) { if (!d) return; free(d->inbuf); free(d); }
const char* fi_error(FastInflate* d) { return d->err ? d->err : "invalid deflate data"; }
size_t fi_in_bytes(FastInflate* d) { return d->consumed - (d->in_end - real_pos(d)); }

#define FI_REFILL() do { bb |= le64(in) << (uint8_t)bl; in += 7 - ((bl >> 3) & 7); bl |= 56; } while (0)
#define FI_CONSUME(e) do { bb >>= (uint8_t)(e); bl -= (e); } while (0)

long fi_read(FastInflate* d, unsigned char* out0, size_t cap, int* finished) {
    *finished = 0;
    if (d->st == FastInflate::S_DONE) { *finished = 1; return 0; }
    // history in front of the output; back-references may not reach before the current member
    memcpy(out0 - d->histLen, d->hist + HIST - d->histLen, d->histLen);
    unsigned char* lo = out0 - (d->memberOut < d->histLen ? (size_t)d->memberOut : d->histLen);
    unsigned char* out = out0;
    unsigned char* const end = out0 + cap;
    unsigned char* crcFrom = out0;      // start of the current member's output within this call
    unsigned char* const outLim = end - SLACK;
    long rc = 0;

    for (;;) {
        if (d->st == FastInflate::S_HEADER) {
            ensure(d);
            if (real_pos(d) >= d->in_end && d->in_eof) {
                if (d->ioerr) { d->err = "read error"; rc = -1; break; }
                if (!d->started) { rc = -2; break; }   // empty input: unexpected eof
                d->st = FastInflate::S_DONE; *finished = 1; break;
            }
            if (!read_gzip_header(d)) {
                // a later member's header that is invalid or cut short: -3 (ISA-L reports this case as an
                // invalid header, whatever its length); the first member's header: truncated or invalid
                if (d->started) { d->err = "invalid gzip header"; rc = -3; }
                else rc = overrun(d) ? -2 : -1;
                break;
            }
            crcFrom = out; lo = out; d->memberOut = 0;
        }
        if (d->st == FastInflate::S_BLOCKHDR) {
            if (out > outLim) break;
            ensure(d);
            d->final_block = getbits(d, 1);
            unsigned type = getbits(d, 2);
            if (type == 0) {
                unsigned drop = d->bitsleft & 7; d->bitbuf >>= drop; d->bitsleft -= drop;
                ensure(d);
                unsigned len = getbits(d, 16), nlen = getbits(d, 16);
                if (overrun(d)) { rc = -2; break; }
                if ((len ^ 0xffff) != nlen) { d->err = "invalid stored block lengths"; rc = -1; break; }
                // continue byte-wise from the real position
                d->in_next = real_pos(d); d->bitbuf = 0; d->bitsleft = 0;
                ST(8, 1); d->stored_left = len; d->st = FastInflate::S_STORED;
            } else if (type == 1) { ST(7, 1); build_fixed(d); d->st = FastInflate::S_HUFF; }
            else if (type == 2) { ST(6, 1); if (!read_dynamic(d)) { rc = overrun(d) ? -2 : -1; break; } d->st = FastInflate::S_HUFF; }
            else { if (overrun(d)) { rc = -2; break; } d->err = "invalid block type"; rc = -1; break; }
        }
        if (d->st == FastInflate::S_STORED) {
            while (d->stored_left && out < end) {
                if (d->in_next >= d->in_end) { if (d->in_eof) { rc = -2; break; } fill_input(d); continue; }
                size_t n = d->stored_left; if ((size_t)(end - out) < n) n = end - out;
                if ((size_t)(d->in_end - d->in_next) < n) n = d->in_end - d->in_next;
                memcpy(out, d->in_next, n); out += n; d->in_next += n; d->stored_left -= (uint32_t)n;
            }
            if (rc) break;
            if (d->stored_left) break;   // output full
            d->st = d->final_block ? FastInflate::S_TRAILER : FastInflate::S_BLOCKHDR;
            continue;
        }
        if (d->st == FastInflate::S_HUFF) {
            const uint32_t* const ll = d->ll; const uint32_t* const dt = d->dt;
            const uint8_t* in = d->in_next; uint64_t bb = d->bitbuf; uint32_t bl = d->bitsleft;
            bool eob = false;
            for (;;) {
                if (out > outLim) break;
                if (d->in_end - in < 48 && !d->in_eof) {
                    d->in_next = in; d->bitbuf = bb; d->bitsleft = (uint8_t)bl;
                    fill_input(d);
                    in = d->in_next;
                }
                // inside the fast loop at most 2 refills (<= 14 bytes) + an 8-byte read follow `in`;
                // at EOF the reads land in the zero PAD and overrun() reports truncation afterwards
                const uint8_t* const inLim = d->in_eof ? d->in_end + 16 : d->in_end - 48;
                if (in > inLim) { rc = -2; break; }
                // ---- FAST SECTION (I1) -------------------------------------------------------
                // The reference loop below works in groups. A group starts at a "checkpoint": the
                // reference loop has just refilled (so in == first byte with unconsumed bits + 7)
                // and tests its exit conditions (out > outLim; in > inLim). A group is then up to
                // three root literals, or fewer literals followed by one match or one subtable
                // literal; the next checkpoint follows the third literal, the match or the subtable
                // literal. End of block and format errors leave the loop from inside a group.
                // Everything the reference loop does is a function of the symbol stream and of
                // (out, bit position) at its checkpoints.
                //
                // We are at a checkpoint now. The fast section decodes the same symbols with t2, and
                //  - only while out <= outLim - FAST_OUT and in <= in_end - FAST_IN at the top of an
                //    iteration, so no checkpoint inside the iteration can meet a reference exit
                //    condition (an iteration adds <= 260 bytes and <= 6 input bytes);
                //  - stops in front of (without consuming) an end-of-block code, an invalid code, an
                //    invalid distance code or a distance that reaches too far back;
                //  - tracks cpOut, the output position after the last match or subtable literal, so
                //    the literals decoded since then number (out - cpOut); the last reference
                //    checkpoint is that count rounded down to a multiple of 3.
                // On exit it backs up to that checkpoint (undoing at most two literals, whose
                // codeword lengths are in litLen) and sets (in, bl, bb) to what the reference loop
                // holds at a checkpoint. The reference loop then continues from there and is the only
                // code that ends a block, reports an error, fills the input buffer or ends a call.
                if (d->in_end - d->inbuf >= FAST_IN && (size_t)(outLim - out0) >= FAST_OUT) {
                    const uint64_t* const t2 = d->t2;
                    unsigned char* const fOutLim = outLim - FAST_OUT;
                    const uint8_t* const fInLim = d->in_end - FAST_IN;
                    unsigned char* const scratchSrc = d->scratch; unsigned char* const scratchDst = d->scratch + 48;
                    unsigned char* cpOut = out;
                    const uint8_t* in0; uint32_t bl0;        // input state at the start of the pending symbol
                    FI_REFILL();
                    uint64_t e = t2[bb & T_MASK];
                    for (;;) {
                        // here: refilled (>= 56 bits), e preloaded and not consumed
                        in0 = in; bl0 = bl;
                        if (out > fOutLim || in > fInLim) break;
                        if (__builtin_expect((e & T_GEN) != 0, 1)) {
                            // literals (0..2), then an optional match; no branch depends on which
                            const uint64_t saved = bb;
                            bb >>= (e & 63); bl -= (uint32_t)(e & 63);
                            const uint64_t en = t2[bb & T_MASK];     // >= 31 bits left, needs <= 12
                            { const uint16_t l2 = (uint16_t)(e >> 16); memcpy(out, &l2, 2); }
                            unsigned char* const dst = out + ((e >> 12) & 3);
                            const size_t len = (size_t)(e >> 32) & 0x1ff;
                            const size_t dist = (size_t)(e >> 48) + (size_t)((saved & ((1ull << (e & 63)) - 1)) >> ((e >> 8) & 0xf));
                            if (__builtin_expect(dist > (size_t)(dst - lo), 0)) break;   // too far back (out not advanced)
                            // without a match (len == 0, dist == 0) the copy below moves scratch bytes
                            const unsigned char* const src = len ? dst - dist : scratchSrc;
                            fi_copy(len ? dst : scratchDst, src, len, dist);
                            out = dst + len;
                            cpOut = len ? out : cpOut;
                            FI_REFILL();
                            e = en;
                            ST(9, 1); ST(10, (out - dst) ? 0 : 1); ST(11, len ? 1 : 0); ST(15, len);
                            continue;
                        }
                        // one symbol through the reference tables
                        unsigned len; uint64_t saved;
                        const uint32_t eo = ll[bb & LL_MASK];
                        if (!(eo & F_EXC)) {
                            if ((int32_t)eo < 0) break;      // (root literals always have a generic entry)
                            saved = bb; bb >>= (uint8_t)eo; bl -= (uint8_t)eo;
                            len = (eo >> 16) + extra_of(saved, eo);
                        } else {
                            if (!(eo & F_SUB)) break;        // end of block or invalid code
                            const uint64_t b1 = bb >> LL_ROOT;
                            const uint32_t es = ll[(eo >> 16) + (b1 & ((1u << ((eo >> 8) & 0xf)) - 1))];
                            if ((int32_t)es < 0) {           // subtable literal: a checkpoint follows it
                                bb = b1 >> (uint8_t)es; bl -= LL_ROOT + (uint8_t)es;
                                *out++ = (unsigned char)(es >> 16);
                                cpOut = out;
                                e = t2[bb & T_MASK];
                                FI_REFILL();
                                ST(12, 1);
                                continue;
                            }
                            if (es & F_EXC) break;           // end of block or invalid code
                            saved = b1; bb = b1 >> (uint8_t)es; bl -= LL_ROOT + (uint8_t)es;
                            len = (es >> 16) + extra_of(saved, es);
                        }
                        // >= 36 bits left (56 - 20). Root distance: <= 21 bits, then <= 12 preload.
                        uint32_t de = dt[bb & D_MASK];
                        if (__builtin_expect(de & F_EXC, 0)) {
                            if (!(de & F_SUB)) break;        // invalid distance code
                            FI_REFILL();                     // 8 root + 7 sub + 13 extra + 12 preload
                            bb >>= D_ROOT; bl -= D_ROOT;
                            de = dt[(de >> 16) + (bb & ((1u << ((de >> 8) & 0xf)) - 1))];
                            if (de & F_EXC) break;           // invalid distance code
                        }
                        saved = bb; bb >>= (uint8_t)de; bl -= (uint8_t)de;
                        const unsigned dist = (de >> 16) + extra_of(saved, de);
                        if (__builtin_expect((size_t)dist > (size_t)(out - lo), 0)) break;   // too far back
                        fi_copy(out, out - dist, len, dist);
                        out += len;
                        cpOut = out;
                        e = t2[bb & T_MASK];
                        FI_REFILL();
                        ST(4, 1);
                    }
                    // bit position (from the start of inbuf) of the first symbol not decoded here
                    size_t bitpos = (size_t)(in0 - d->inbuf) * 8 - (uint8_t)bl0;
                    const unsigned back = (unsigned)((size_t)(out - cpOut) % 3);
                    ST(13, 1); ST(14, back);
                    if (back) {
                        out -= back;
                        bitpos -= d->litLen[out[0]];
                        if (back == 2) bitpos -= d->litLen[out[1]];
                    }
                    // the reference loop's state at a checkpoint
                    in = d->inbuf + ((bitpos + 7) >> 3) + 7;
                    bl = (uint32_t)((size_t)(in - d->inbuf) * 8 - bitpos);
                    bb = le64(d->inbuf + (bitpos >> 3)) >> (bitpos & 7);
                }
                // ---- reference loop (unchanged) ----------------------------------------------
                FI_REFILL();
                uint32_t e = ll[bb & LL_MASK];
                do {
                    uint64_t saved = bb; FI_CONSUME(e);
                    if ((int32_t)e < 0) {                       // literal (root table: <= 11 bits)
                        unsigned lit = e >> 16;
                        e = ll[bb & LL_MASK]; saved = bb; FI_CONSUME(e);
                        *out++ = (unsigned char)lit;
                        if ((int32_t)e < 0) {
                            lit = e >> 16;
                            e = ll[bb & LL_MASK]; saved = bb; FI_CONSUME(e);
                            *out++ = (unsigned char)lit;
                            if ((int32_t)e < 0) {               // 33 bits used; preload needs 11 more
                                lit = e >> 16;
                                e = ll[bb & LL_MASK];
                                FI_REFILL();
                                *out++ = (unsigned char)lit;
                                ST(0, 3);
                                continue;
                            }
                        }
                    }
                    if (__builtin_expect(e & F_EXC, 0)) {
                        if (e & F_SUB) {
                            ST(5, 1);
                            e = ll[(e >> 16) + (bb & ((1u << ((e >> 8) & 0xf)) - 1))];
                            saved = bb; FI_CONSUME(e);
                            if ((int32_t)e < 0) {
                                *out++ = (unsigned char)(e >> 16);
                                e = ll[bb & LL_MASK];
                                FI_REFILL();
                                continue;
                            }
                            if (e & F_EXC) {
                                if (e & F_EOB) { eob = true; break; }
                                d->err = "invalid literal/length code"; rc = -1; break;
                            }
                        } else if (e & F_EOB) {
                            eob = true; break;
                        } else {
                            d->err = "invalid literal/length code"; rc = -1; break;
                        }
                    }
                    // match: <= 22 literal bits + length (<= 20 bits) used since the last refill
                    const unsigned len = (e >> 16) + extra_of(saved, e);
                    e = dt[bb & D_MASK];
                    if ((uint8_t)bl < 32) FI_REFILL();          // root distance <= 21 bits + 11 preload
                    if (__builtin_expect(e & F_EXC, 0)) {
                        if (!(e & F_SUB)) { d->err = "invalid distance code"; rc = -1; break; }
                        if ((uint8_t)bl < 39) FI_REFILL();      // 8 root + 7 sub + 13 extra + 11 preload
                        bb >>= D_ROOT; bl -= D_ROOT;
                        e = dt[(e >> 16) + (bb & ((1u << ((e >> 8) & 0xf)) - 1))];
                        if (e & F_EXC) { d->err = "invalid distance code"; rc = -1; break; }
                    }
                    saved = bb; FI_CONSUME(e);
                    const unsigned dist = (e >> 16) + extra_of(saved, e);
                    if (__builtin_expect((size_t)dist > (size_t)(out - lo), 0)) { d->err = "invalid distance too far back"; rc = -1; break; }
                    const unsigned char* src = out - dist;
                    unsigned char* dst = out;
                    out += len;
                    e = ll[bb & LL_MASK];
                    FI_REFILL();
                    ST(1, 1); ST(2, len);
                    if (__builtin_expect(dist >= 8, 1)) {
                        cp8(dst, src); cp8(dst + 8, src + 8); cp8(dst + 16, src + 16); cp8(dst + 24, src + 24); cp8(dst + 32, src + 32);
                        if (__builtin_expect(len > 40, 0)) {
                            dst += 40; src += 40;
                            do { cp8(dst, src); dst += 8; src += 8; } while (dst < out);
                        }
                    } else if (dist == 1) {
                        const uint64_t v = 0x0101010101010101ull * src[0];
                        st8(dst, v); st8(dst + 8, v); st8(dst + 16, v); st8(dst + 24, v);
                        if (len > 32) { dst += 32; do { st8(dst, v); dst += 8; } while (dst < out); }
                    } else {
                        // each 8-byte copy produces `dist` correct bytes (dist in 2..7)
                        cp8(dst, src); src += dist; dst += dist;
                        cp8(dst, src); src += dist; dst += dist;
                        while (dst < out) { cp8(dst, src); src += dist; dst += dist; }
                    }
                } while (out <= outLim && in <= inLim);
                if (rc || eob) break;
            }
            d->in_next = in; d->bitbuf = bb; d->bitsleft = (uint8_t)bl;
            if (overrun(d)) rc = -2;     // decoded past the real end of input (zero padding): truncation,
                                         // even if the padding then decoded as an invalid code
            if (rc) break;
            if (!eob) break;   // output full
            d->st = d->final_block ? FastInflate::S_TRAILER : FastInflate::S_BLOCKHDR;
            continue;
        }
        if (d->st == FastInflate::S_TRAILER) {
            unsigned drop = d->bitsleft & 7; d->bitbuf >>= drop; d->bitsleft -= drop;
            ensure(d);
            uint32_t crc = getbits(d, 32), isz = getbits(d, 32);
            if (overrun(d)) { rc = -2; break; }
            d->crc = libdeflate_crc32(d->crc, crcFrom, out - crcFrom);
            d->isize += (uint32_t)(out - crcFrom);
            crcFrom = out;
            if (crc != d->crc) { d->err = "incorrect data check"; rc = -1; break; }
            if (isz != d->isize) { d->err = "incorrect length check"; rc = -1; break; }
            d->st = FastInflate::S_HEADER;
            continue;
        }
        if (d->st == FastInflate::S_DONE) { *finished = 1; break; }
    }
    if (rc) return rc;
    // running checksum for the part of the current member produced in this call
    if (d->st != FastInflate::S_HEADER && d->st != FastInflate::S_DONE) {
        d->crc = libdeflate_crc32(d->crc, crcFrom, out - crcFrom);
        d->isize += (uint32_t)(out - crcFrom);
        d->memberOut += (unsigned long long)(out - crcFrom);
    }
    // keep the last 32 KiB as history for the next call
    size_t produced = out - out0;
    size_t total = produced + d->histLen;
    size_t keep = total < HIST ? total : HIST;
    memmove(d->hist + HIST - keep, out - keep, keep);
    d->histLen = keep;
    if (d->st == FastInflate::S_HEADER && d->in_eof) {
        ensure(d);
        if (real_pos(d) >= d->in_end) {
            if (d->ioerr) { d->err = "read error"; return -1; }
            d->st = FastInflate::S_DONE; *finished = 1;
        }
    }
    return (long)produced;
}
