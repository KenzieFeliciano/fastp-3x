// fqgz: FASTQ-structure-aware gzip member encoder (candidate prototype, not baseline code).
// Emits standard RFC1952 members; falls back to libdeflate at the configured level for any
// input that is not canonical 4-line FASTQ, is empty, or exceeds 2 MiB.
#include "fqgz.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <libdeflate.h>
#include <mutex>
#if defined(__aarch64__)
#include <arm_neon.h>
#endif

namespace {
typedef struct { uint32_t lits; uint16_t len; uint16_t dist; } tok_t; // `lits` literals precede the match

static uint8_t lcode[259], lextra[259]; static uint16_t lbase[259];
static const uint16_t LBASE[29] = {3,4,5,6,7,8,9,10,11,13,15,17,19,23,27,31,35,43,51,59,67,83,99,115,131,163,195,227,258};
static const uint8_t LEXT[29] = {0,0,0,0,0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3,4,4,4,4,5,5,5,5,0};
static const uint16_t DBASE[30] = {1,2,3,4,5,7,9,13,17,25,33,49,65,97,129,193,257,385,513,769,1025,1537,2049,3073,4097,6145,8193,12289,16385,24577};
static const uint8_t DEXT[30] = {0,0,0,0,1,1,2,2,3,3,4,4,5,5,6,6,7,7,8,8,9,9,10,10,11,11,12,12,13,13};
static uint8_t dsmall[513], dbig[256];
static void init_tables(void) {
  for (int c = 0; c < 28; c++) { int hi = (c == 27) ? 257 : LBASE[c + 1] - 1; for (int l = LBASE[c]; l <= hi; l++) { lcode[l] = c; lextra[l] = LEXT[c]; lbase[l] = LBASE[c]; } }
  lcode[258] = 28; lextra[258] = 0; lbase[258] = 258;
  for (int d = 1; d <= 512; d++) { int c = 0; while (c < 29 && DBASE[c + 1] <= d) c++; dsmall[d] = c; }
  for (int i = 4; i < 256; i++) { int d = (i << 7) + 1, c = 0; while (c < 29 && DBASE[c + 1] <= d) c++; dbig[i] = c; }
}
static inline int dcodef(int d) { return d <= 512 ? dsmall[d] : dbig[(d - 1) >> 7]; }

// ---------- length-limited Huffman (package-merge) ----------
typedef struct { uint64_t w; int leaf, a, b; } pmnode;
static thread_local pmnode pool[20000];
static void pm_count(int x, uint8_t* len) { while (pool[x].leaf < 0) { pm_count(pool[x].a, len); x = pool[x].b; } len[pool[x].leaf]++; }
static void huff_lengths(const uint32_t* freq, int n, int limit, uint8_t* len) {
  int idx[300], m = 0;
  for (int i = 0; i < n; i++) { len[i] = 0; if (freq[i]) idx[m++] = i; }
  if (m == 0) return; if (m == 1) { len[idx[0]] = 1; return; }
  for (int i = 1; i < m; i++) { int v = idx[i], j = i - 1; while (j >= 0 && freq[idx[j]] > freq[v]) { idx[j + 1] = idx[j]; j--; } idx[j + 1] = v; }
  int np = 0, leaves[300];
  for (int i = 0; i < m; i++) { pool[np].w = freq[idx[i]]; pool[np].leaf = idx[i]; leaves[i] = np++; }
  int cur[600], nc = m; for (int i = 0; i < m; i++) cur[i] = leaves[i];
  for (int it = 1; it < limit; it++) {
    int pk[300], npk = 0;
    for (int i = 0; i + 1 < nc; i += 2) { pool[np].w = pool[cur[i]].w + pool[cur[i + 1]].w; pool[np].leaf = -1; pool[np].a = cur[i]; pool[np].b = cur[i + 1]; pk[npk++] = np++; }
    int k = 0, i = 0, j = 0, nx[600];
    while (i < m || j < npk) { if (j >= npk || (i < m && pool[leaves[i]].w <= pool[pk[j]].w)) nx[k++] = leaves[i++]; else nx[k++] = pk[j++]; }
    nc = k; memcpy(cur, nx, sizeof(int) * k);
  }
  for (int t = 0; t < 2 * m - 2; t++) pm_count(cur[t], len);
}
static void huff_codes(const uint8_t* len, int n, uint16_t* code) {
  int bl[16] = {0}, next[16] = {0}; for (int i = 0; i < n; i++) bl[len[i]]++; bl[0] = 0;
  int c = 0; for (int b = 1; b < 16; b++) { c = (c + bl[b - 1]) << 1; next[b] = c; }
  for (int i = 0; i < n; i++) if (len[i]) { int v = next[len[i]]++, r = 0; for (int b = 0; b < len[i]; b++) { r = (r << 1) | (v & 1); v >>= 1; } code[i] = r; }
}

// ---------- encoder state ----------
typedef struct {
  uint32_t htab[1 << 15];   // sequence 8-byte hash -> last position
  uint32_t qtab[1 << 14];   // quality 4-byte hash -> last position
  int32_t cum[(1 << 21) + 8];
  int16_t litc[256], lenc[259], distc[30]; // costs in 1/16 bit
  int have;
  uint32_t lf[286], df[30];
  uint32_t lfs[4][256];
  tok_t tok[1 << 20];
  struct libdeflate_compressor* fb; long fallbacks;
  int seqhash; int lazy; int qhash; int frozen;
} enc_t;

static void costs_default(enc_t* e, const uint8_t* in, size_t n) {
  uint32_t h[256] = {0}; uint64_t t = 0; for (size_t i = 0; i < n; i += 5) { h[in[i]]++; t++; }
  for (int i = 0; i < 256; i++) { double b = -__builtin_log2((h[i] + 0.5) / (t + 128.0)) + 0.3; if (b > 14) b = 14; e->litc[i] = (int16_t)(b * 16); }
  for (int l = 3; l <= 258; l++) e->lenc[l] = (int16_t)((6 + lextra[l]) * 16);
  for (int c = 0; c < 30; c++) e->distc[c] = (int16_t)((5 + DEXT[c]) * 16);
}
static inline int mcost(const enc_t* e, int l, int d) { return e->lenc[l] + e->distc[dcodef(d)]; }

static inline int matchlen(const uint8_t* a, const uint8_t* b, int max) {
  int l = 0;
#if defined(__aarch64__)
  while (l + 16 <= max) {
    uint8x16_t eq = vceqq_u8(vld1q_u8(a + l), vld1q_u8(b + l));
    uint64_t m = vget_lane_u64(vreinterpret_u64_u8(vshrn_n_u16(vreinterpretq_u16_u8(eq), 4)), 0);
    if (m != ~0ull) return l + (__builtin_ctzll(~m) >> 2);
    l += 16;
  }
#endif
  while (l + 8 <= max) { uint64_t x, y; memcpy(&x, a + l, 8); memcpy(&y, b + l, 8); uint64_t z = x ^ y; if (z) return l + (__builtin_ctzll(z) >> 3); l += 8; }
  while (l < max && a[l] == b[l]) l++;
  return l;
}
static inline int best_gain(const enc_t* e, const uint8_t* in, size_t n, size_t p, const uint32_t* cand, int nc, int* bl, int* bdist) {
  int max = (int)((n - p) < 258 ? (n - p) : 258); int bg = 0, best = 0, bd = 0;
  if (max < 3) { *bl = 0; return 0; }
  uint32_t a; memcpy(&a, in + p, 4); a &= 0xffffff;
  for (int c = 0; c < nc; c++) { uint32_t d = cand[c]; if (d - 1 >= (p < 32768 ? p : 32768)) continue;
    uint32_t b; memcpy(&b, in + p - d, 4); if ((b & 0xffffff) != a) continue;
    int l = matchlen(in + p, in + p - d, max);
    int g = e->cum[p + l] - e->cum[p] - mcost(e, l, d); if (g > bg) { bg = g; best = l; bd = d; } }
  *bl = best; *bdist = bd; return bg;
}

#define EMIT_LIT(c) do { e->lf[(c)]++; lits++; } while (0)
#define EMIT_MATCH(L, D) do { e->tok[nt].lits = lits; e->tok[nt].len = (L); e->tok[nt].dist = (D); nt++; lits = 0; e->lf[257 + lcode[(L)]]++; e->df[dcodef(D)]++; } while (0)

static inline uint32_t h8(const uint8_t* q) { uint64_t x; memcpy(&x, q, 8); return (uint32_t)((x * 0x9E3779B97F4A7C15ull) >> 49); }
static inline uint32_t h4(const uint8_t* q) { uint32_t x; memcpy(&x, q, 4); return (x * 0x9E3779B1u) >> 18; }

static long parse(enc_t* e, const uint8_t* in, size_t n, uint32_t* trailing) {
  {
    int32_t acc = 0; e->cum[0] = 0; size_t k = 0;
#if defined(__aarch64__)
    // costs are <= 240 (1/16 bit units), so a byte table + in-register prefix scan is exact
    uint8_t t8[256]; for (int i = 0; i < 256; i++) t8[i] = (uint8_t)e->litc[i];
    uint8x16x4_t T0 = {{vld1q_u8(t8), vld1q_u8(t8 + 16), vld1q_u8(t8 + 32), vld1q_u8(t8 + 48)}};
    uint8x16x4_t T1 = {{vld1q_u8(t8 + 64), vld1q_u8(t8 + 80), vld1q_u8(t8 + 96), vld1q_u8(t8 + 112)}};
    uint8x16x4_t T2 = {{vld1q_u8(t8 + 128), vld1q_u8(t8 + 144), vld1q_u8(t8 + 160), vld1q_u8(t8 + 176)}};
    uint8x16x4_t T3 = {{vld1q_u8(t8 + 192), vld1q_u8(t8 + 208), vld1q_u8(t8 + 224), vld1q_u8(t8 + 240)}};
    const uint16x8_t z = vdupq_n_u16(0);
    for (; k + 16 <= n; k += 16) {
      uint8x16_t ix = vld1q_u8(in + k);
      uint8x16_t v = vqtbl4q_u8(T0, ix);
      v = vorrq_u8(v, vqtbl4q_u8(T1, vsubq_u8(ix, vdupq_n_u8(64))));
      v = vorrq_u8(v, vqtbl4q_u8(T2, vsubq_u8(ix, vdupq_n_u8(128))));
      v = vorrq_u8(v, vqtbl4q_u8(T3, vsubq_u8(ix, vdupq_n_u8(192))));
      uint16x8_t lo = vmovl_u8(vget_low_u8(v)), hi = vmovl_u8(vget_high_u8(v));
      lo = vaddq_u16(lo, vextq_u16(z, lo, 7)); lo = vaddq_u16(lo, vextq_u16(z, lo, 6)); lo = vaddq_u16(lo, vextq_u16(z, lo, 4));
      hi = vaddq_u16(hi, vextq_u16(z, hi, 7)); hi = vaddq_u16(hi, vextq_u16(z, hi, 6)); hi = vaddq_u16(hi, vextq_u16(z, hi, 4));
      hi = vaddq_u16(hi, vdupq_n_u16(vgetq_lane_u16(lo, 7)));
      int32x4_t a = vdupq_n_s32(acc);
      vst1q_s32(e->cum + k + 1,  vaddq_s32(a, vreinterpretq_s32_u32(vmovl_u16(vget_low_u16(lo)))));
      vst1q_s32(e->cum + k + 5,  vaddq_s32(a, vreinterpretq_s32_u32(vmovl_u16(vget_high_u16(lo)))));
      vst1q_s32(e->cum + k + 9,  vaddq_s32(a, vreinterpretq_s32_u32(vmovl_u16(vget_low_u16(hi)))));
      vst1q_s32(e->cum + k + 13, vaddq_s32(a, vreinterpretq_s32_u32(vmovl_u16(vget_high_u16(hi)))));
      acc += vgetq_lane_u16(hi, 7);
    }
#endif
    for (; k < n; k++) { acc += e->litc[in[k]]; e->cum[k + 1] = acc; }
  }
  memset(e->htab, 0xff, sizeof e->htab); memset(e->qtab, 0xff, sizeof e->qtab);
  memset(e->lf, 0, sizeof e->lf); memset(e->df, 0, sizeof e->df); memset(e->lfs, 0, sizeof e->lfs);
  long nt = 0; uint32_t lits = 0; size_t i = 0, p = 0; int nrec = 0;
  size_t hS[8], hE[8], qS[8];
  while (i < n) {
    if (in[i] != '@') return -1;
    size_t rs = i;
    const uint8_t* x1 = (const uint8_t*)memchr(in + i, '\n', n - i); if (!x1) return -1; size_t hEnd = x1 - in + 1;
    const uint8_t* x2 = (const uint8_t*)memchr(in + hEnd, '\n', n - hEnd); if (!x2) return -1; size_t sEnd = x2 - in + 1;
    if (sEnd >= n || in[sEnd] != '+') return -1;
    const uint8_t* x3 = (const uint8_t*)memchr(in + sEnd, '\n', n - sEnd); if (!x3) return -1; size_t pEnd = x3 - in + 1;
    const uint8_t* x4 = (const uint8_t*)memchr(in + pEnd, '\n', n - pEnd); if (!x4) return -1; size_t qEnd = x4 - in + 1;
    int K = nrec < 4 ? nrec : 4;
    // ---- header ----
    uint32_t hc[4]; int nh = 0;
    for (int k = 1; k <= K && k <= 2; k++) { int r = (nrec - k) & 7; hc[nh++] = (uint32_t)(rs - hS[r]); hc[nh++] = (uint32_t)(hEnd - hE[r]); }
    while (p < hEnd) {
      int best, bd; int g = best_gain(e, in, n, p, hc, nh, &best, &bd);
      if (g > 0) { EMIT_MATCH(best, bd); p += best; } else { EMIT_LIT(in[p]); p++; }
    }
    // ---- sequence: literals + long matches (hash insert every position, query every 4th) ----
    size_t sStop = sEnd - 1;
    if (!e->seqhash && p < sStop) {
      // pure literal run: 4-way split counters avoid store-to-load chains on repeated bases
      lits += (uint32_t)(sStop - p);
#if defined(__aarch64__)
      {
        // count A/C/G/T/N 16 at a time (u8 lane counters; a line has < 255*16 bases per flush)
        const uint8x16_t kA = vdupq_n_u8('A'), kC = vdupq_n_u8('C'), kG = vdupq_n_u8('G'), kT = vdupq_n_u8('T'), kN = vdupq_n_u8('N');
        uint8x16_t cA = vdupq_n_u8(0), cC = cA, cG = cA, cT = cA, cN = cA; int blocks = 0;
        for (; p + 16 <= sStop; p += 16) {
          uint8x16_t v = vld1q_u8(in + p);
          uint8x16_t mA = vceqq_u8(v, kA), mC = vceqq_u8(v, kC), mG = vceqq_u8(v, kG), mT = vceqq_u8(v, kT), mN = vceqq_u8(v, kN);
          uint8x16_t any = vorrq_u8(vorrq_u8(vorrq_u8(mA, mC), vorrq_u8(mG, mT)), mN);
          if (vminvq_u8(any) != 0xFF) { for (int k = 0; k < 16; k++) e->lfs[k & 3][in[p + k]]++; continue; }
          cA = vsubq_u8(cA, mA); cC = vsubq_u8(cC, mC); cG = vsubq_u8(cG, mG); cT = vsubq_u8(cT, mT); cN = vsubq_u8(cN, mN);
          if (++blocks == 255) {
            e->lfs[0]['A'] += vaddlvq_u8(cA); e->lfs[0]['C'] += vaddlvq_u8(cC); e->lfs[0]['G'] += vaddlvq_u8(cG); e->lfs[0]['T'] += vaddlvq_u8(cT); e->lfs[0]['N'] += vaddlvq_u8(cN);
            cA = vdupq_n_u8(0); cC = cA; cG = cA; cT = cA; cN = cA; blocks = 0;
          }
        }
        e->lfs[0]['A'] += vaddlvq_u8(cA); e->lfs[0]['C'] += vaddlvq_u8(cC); e->lfs[0]['G'] += vaddlvq_u8(cG); e->lfs[0]['T'] += vaddlvq_u8(cT); e->lfs[0]['N'] += vaddlvq_u8(cN);
      }
#endif
      for (; p + 4 <= sStop; p += 4) { e->lfs[0][in[p]]++; e->lfs[1][in[p + 1]]++; e->lfs[2][in[p + 2]]++; e->lfs[3][in[p + 3]]++; }
      for (; p < sStop; p++) e->lfs[0][in[p]]++;
    }
    while (p < sStop) {
      size_t lim = sStop >= 8 ? sStop - 8 : 0;
      if (e->seqhash && p + 8 <= sStop) {
        uint32_t h = h8(in + p); uint32_t c = e->htab[h]; e->htab[h] = (uint32_t)p;
        if ((p & 3) == 0) {
          size_t src = (size_t)-1;
          uint64_t a, b; memcpy(&a, in + p, 8);
          if (p > hEnd) { memcpy(&b, in + p - 1, 8); if (a == b) src = p - 1; }               // homopolymer run
          if (src == (size_t)-1 && c != 0xffffffffu && p - c <= 32768) { memcpy(&b, in + c, 8); if (a == b) src = c; }
          if (src != (size_t)-1) {
            int max = (int)((n - p) < 258 ? (n - p) : 258);
            int l = matchlen(in + p, in + src, max);
            size_t d = p - src;
            if (l >= 12 || (d == 1 && l >= 8)) {
              int back = 0; while (back < 3 && back < (int)lits && p - back > hEnd && src - back > 0 && in[p - back - 1] == in[src - back - 1] && l + back < 258) back++;
              for (int k = 0; k < back; k++) e->lf[in[p - k - 1]]--;
              lits -= back; p -= back; l += back;
              EMIT_MATCH(l, (int)d);
              size_t end = p + l; for (size_t q = p + 1; q < end && q + 8 <= sStop; q++) e->htab[h8(in + q)] = (uint32_t)q;
              p = end; continue;
            }
          }
        }
      }
      (void)lim;
      EMIT_LIT(in[p]); p++;
    }
    // ---- '\n' + plus line + quality ----
    size_t qStart = pEnd;
    uint32_t qc[8]; int base = 0;
    for (int k = 1; k <= K; k++) { int r = (nrec - k) & 7; qc[base++] = (uint32_t)(qStart - qS[r]); }
    while (p < qEnd) {
      int nq = base;
      if (p > qStart) qc[nq++] = 1;
      uint32_t hh = 0; int hashed = 0;
      if (e->qhash && p >= qStart && p + 4 <= qEnd) { hh = h4(in + p); uint32_t hp = e->qtab[hh]; if (hp != 0xffffffffu) qc[nq++] = (uint32_t)(p - hp); e->qtab[hh] = (uint32_t)p; hashed = 1; }
      int best, bd; int g = best_gain(e, in, n, p, qc, nq, &best, &bd);
      if (e->lazy && g > 0 && best < 16 && p + 1 < qEnd) {
        uint32_t q2[8]; int n2 = 0; for (int k = 0; k < base; k++) q2[n2++] = qc[k]; if (p + 1 > qStart) q2[n2++] = 1;
        if (e->qhash && p + 1 >= qStart && p + 5 <= qEnd) { uint32_t hp = e->qtab[h4(in + p + 1)]; if (hp != 0xffffffffu) q2[n2++] = (uint32_t)(p + 1 - hp); }
        int b2, d2; int g2 = best_gain(e, in, n, p + 1, q2, n2, &b2, &d2);
        if (g2 > g + 8) g = 0;
      }
      (void)hashed;
      if (g > 0) {
        size_t end = p + best;
        if (e->qhash) {
          // insert positions [lo, hi); skip q when q+1 (also inserted) has the same 4-gram (same bucket, overwritten)
          size_t lo = p + 1 > qStart ? p + 1 : qStart;
          size_t hi = end < (qEnd >= 3 ? qEnd - 3 : 0) ? end : (qEnd >= 3 ? qEnd - 3 : 0);
          size_t q = lo;
          for (; q + 4 < hi; q += 4) {
            uint64_t x; memcpy(&x, in + q, 8);
            uint32_t w0 = (uint32_t)x, w1 = (uint32_t)(x >> 8), w2 = (uint32_t)(x >> 16), w3 = (uint32_t)(x >> 24), w4 = (uint32_t)(x >> 32);
            // all four successors q+1..q+4 are < hi here, so the skip rule reduces to w_i == w_{i+1}
            if (w0 != w1) e->qtab[(w0 * 0x9E3779B1u) >> 18] = (uint32_t)q;
            if (w1 != w2) e->qtab[(w1 * 0x9E3779B1u) >> 18] = (uint32_t)(q + 1);
            if (w2 != w3) e->qtab[(w2 * 0x9E3779B1u) >> 18] = (uint32_t)(q + 2);
            if (w3 != w4) e->qtab[(w3 * 0x9E3779B1u) >> 18] = (uint32_t)(q + 3);
          }
          for (; q < hi; q++) {
            uint32_t g0, g1; memcpy(&g0, in + q, 4); memcpy(&g1, in + q + 1, 4);
            if (g0 == g1 && q + 1 < hi) continue;
            e->qtab[h4(in + q)] = (uint32_t)q;
          }
        }
        EMIT_MATCH(best, bd); p = end;
      } else { EMIT_LIT(in[p]); p++; }
    }
    int r = nrec & 7; hS[r] = rs; hE[r] = hEnd; qS[r] = qStart; nrec++;
    i = qEnd;
  }
  *trailing = lits;
  return nt;
}

// ---------- bit writer (branchless 64-bit) ----------
typedef struct { uint8_t* p; uint64_t acc; unsigned n; } bw_t;
static inline void bw_put(bw_t* b, uint64_t v, unsigned k) { b->acc |= v << b->n; b->n += k; }
static inline void bw_flush(bw_t* b) { memcpy(b->p, &b->acc, 8); unsigned bytes = b->n >> 3; b->p += bytes; b->acc = bytes == 8 ? 0 : b->acc >> (bytes * 8); b->n &= 7; }
static void bw_final(bw_t* b) { bw_flush(b); if (b->n) { *b->p++ = (uint8_t)b->acc; } b->n = 0; b->acc = 0; }

static void write_block(enc_t* e, const uint8_t* in, long nt, uint32_t trailing, bw_t* bw) {
  for (int s = 0; s < 4; s++) for (int i = 0; i < 256; i++) e->lf[i] += e->lfs[s][i];
  e->lf[256]++;
  uint8_t ll[286], dl[30]; uint16_t lc[286], dc[30];
  huff_lengths(e->lf, 286, 15, ll); huff_lengths(e->df, 30, 15, dl);
  int ndist = 0; for (int i = 0; i < 30; i++) if (dl[i]) ndist++;
  if (ndist == 0) dl[0] = 1; else if (ndist == 1) { if (!dl[0]) dl[0] = 1; else dl[1] = 1; }
  huff_codes(ll, 286, lc); huff_codes(dl, 30, dc);
  // next member's cost model (not updated when the per-file model is frozen)
  if (!e->frozen) {
  for (int i = 0; i < 256; i++) e->litc[i] = (int16_t)((ll[i] ? ll[i] : 14) * 16);
  for (int l = 3; l <= 258; l++) e->lenc[l] = (int16_t)(((ll[257 + lcode[l]] ? ll[257 + lcode[l]] : 12) + lextra[l]) * 16);
  for (int c = 0; c < 30; c++) e->distc[c] = (int16_t)(((dl[c] ? dl[c] : 10) + DEXT[c]) * 16);
  }
  e->have = 1;
  int hlit = 286; while (hlit > 257 && !ll[hlit - 1]) hlit--;
  int hdist = 30; while (hdist > 1 && !dl[hdist - 1]) hdist--;
  uint8_t all[316]; int na = 0; for (int i = 0; i < hlit; i++) all[na++] = ll[i]; for (int i = 0; i < hdist; i++) all[na++] = dl[i];
  uint8_t rs[400], rx[400]; int nr = 0;
  for (int i = 0; i < na;) {
    int v = all[i], r = 1; while (i + r < na && all[i + r] == v) r++;
    if (v == 0 && r >= 3) { int k = r > 138 ? 138 : r; if (k >= 11) { rs[nr] = 18; rx[nr++] = k - 11; } else { rs[nr] = 17; rx[nr++] = k - 3; } i += k; }
    else if (v != 0 && r >= 4) { rs[nr] = v; rx[nr++] = 0; int k = r - 1; if (k > 6) k = 6; rs[nr] = 16; rx[nr++] = k - 3; i += 1 + k; }
    else { rs[nr] = v; rx[nr++] = 0; i++; }
  }
  uint32_t cf[19] = {0}; for (int i = 0; i < nr; i++) cf[rs[i]]++;
  uint8_t cl[19]; uint16_t cc[19]; huff_lengths(cf, 19, 7, cl); huff_codes(cl, 19, cc);
  static const uint8_t ord[19] = {16,17,18,0,8,7,9,6,10,5,11,4,12,3,13,2,14,1,15};
  int hclen = 19; while (hclen > 4 && !cl[ord[hclen - 1]]) hclen--;
  bw_put(bw, 1, 1); bw_put(bw, 2, 2); bw_put(bw, hlit - 257, 5); bw_put(bw, hdist - 1, 5); bw_put(bw, hclen - 4, 4); bw_flush(bw);
  for (int i = 0; i < hclen; i++) { bw_put(bw, cl[ord[i]], 3); bw_flush(bw); }
  for (int i = 0; i < nr; i++) { bw_put(bw, cc[rs[i]], cl[rs[i]]); if (rs[i] == 16) bw_put(bw, rx[i], 2); else if (rs[i] == 17) bw_put(bw, rx[i], 3); else if (rs[i] == 18) bw_put(bw, rx[i], 7); bw_flush(bw); }
  // combined literal table: code | (len << 16)
  uint32_t lit[256]; int maxll = 0; for (int i = 0; i < 256; i++) { lit[i] = lc[i] | ((uint32_t)ll[i] << 16); if (ll[i] > maxll) maxll = ll[i]; }
  const bool quad = maxll <= 14;   // 4 x 14 + 7 pending bits <= 63
  const uint8_t* q = in;
  for (long k = 0; k <= nt; k++) {
    uint32_t L = k < nt ? e->tok[k].lits : trailing;
    uint32_t j = 0;
    if (quad) {
      for (; j + 4 <= L; j += 4) {
        uint32_t a = lit[q[j]], b = lit[q[j + 1]], c = lit[q[j + 2]], d = lit[q[j + 3]];
        unsigned la = a >> 16, lb = b >> 16, lcn = c >> 16, ld = d >> 16;
        uint64_t v = (uint64_t)(a & 0xffff) | ((uint64_t)(b & 0xffff) << la) | ((uint64_t)(c & 0xffff) << (la + lb)) | ((uint64_t)(d & 0xffff) << (la + lb + lcn));
        bw_put(bw, v, la + lb + lcn + ld); bw_flush(bw);
      }
    } else {
      for (; j + 3 <= L; j += 3) {
        uint32_t a = lit[q[j]], b = lit[q[j + 1]], c = lit[q[j + 2]];
        unsigned la = a >> 16, lb = b >> 16, lcn = c >> 16;
        uint64_t v = (uint64_t)(a & 0xffff) | ((uint64_t)(b & 0xffff) << la) | ((uint64_t)(c & 0xffff) << (la + lb));
        bw_put(bw, v, la + lb + lcn); bw_flush(bw);
      }
    }
    for (; j < L; j++) { uint32_t a = lit[q[j]]; bw_put(bw, a & 0xffff, a >> 16); }
    bw_flush(bw);
    q += L;
    if (k == nt) break;
    int ML = e->tok[k].len, c = lcode[ML]; bw_put(bw, lc[257 + c], ll[257 + c]); bw_put(bw, ML - lbase[ML], lextra[ML]);
    int D = e->tok[k].dist, x = dcodef(D); bw_put(bw, dc[x], dl[x]); bw_flush(bw); bw_put(bw, D - DBASE[x], DEXT[x]); bw_flush(bw);
    q += ML;
  }
  bw_put(bw, lc[256], ll[256]);
}

static size_t fq_gzip_impl(enc_t* e, const uint8_t* in, size_t n, uint8_t* out, size_t cap) {
  if (n == 0 || n > (1u << 21)) { e->fallbacks++; return libdeflate_gzip_compress(e->fb, in, n, out, cap); }
  if (!e->have) {
    // cold encoder: one discarded warm-up pass so parse decisions use real Huffman costs
    costs_default(e, in, n);
    uint32_t tr = 0; long wt = parse(e, in, n, &tr);
    if (wt >= 0) {
      uint8_t* scratch = (uint8_t*)malloc(2 * n + 4096);
      bw_t wb = {scratch, 0, 0};
      write_block(e, in, wt, tr, &wb);
      free(scratch);
    }
  }
  uint32_t trailing = 0; long nt = parse(e, in, n, &trailing);
  if (nt < 0) { e->fallbacks++; return libdeflate_gzip_compress(e->fb, in, n, out, cap); }
  static const uint8_t hdr[10] = {0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff};
  memcpy(out, hdr, 10);
  bw_t bw = {out + 10, 0, 0};
  write_block(e, in, nt, trailing, &bw);
  bw_final(&bw); uint8_t* o = bw.p;
  uint32_t crc = libdeflate_crc32(0, in, n); memcpy(o, &crc, 4); o += 4; uint32_t isz = (uint32_t)n; memcpy(o, &isz, 4); o += 4;
  return o - out;
}


std::once_flag gTablesOnce;
}  // namespace

FqGz* fqgz_new(int fallbackLevel) {
    std::call_once(gTablesOnce, init_tables);
    enc_t* e = (enc_t*)calloc(1, sizeof(enc_t));
    e->fb = libdeflate_alloc_compressor(fallbackLevel);
    e->seqhash = 1; e->lazy = 1; e->qhash = 1;
    return (FqGz*)e;
}
void fqgz_free(FqGz* g) {
    enc_t* e = (enc_t*)g;
    if (!e) return;
    libdeflate_free_compressor(e->fb);
    free(e);
}
void fqgz_warm(FqGz* g, const char* inc, size_t n) {
    // derive a cost model from this member alone: default costs -> parse -> Huffman lengths
    enc_t* e = (enc_t*)g;
    const uint8_t* in = (const uint8_t*)inc;
    e->frozen = 0;
    if (n == 0 || n > (1u << 21)) { e->have = 0; return; }
    costs_default(e, in, n);
    uint32_t tr = 0; long nt = parse(e, in, n, &tr);
    if (nt >= 0) {
      uint8_t* scratch = (uint8_t*)malloc(2 * n + 4096);
      bw_t wb = {scratch, 0, 0};
      write_block(e, in, nt, tr, &wb);
      free(scratch);
    }
    e->have = 1;
}
void fqgz_get_costs(FqGz* g, FqCosts* out) {
    enc_t* e = (enc_t*)g;
    memcpy(out->litc, e->litc, sizeof out->litc); memcpy(out->lenc, e->lenc, sizeof out->lenc); memcpy(out->distc, e->distc, sizeof out->distc);
}
void fqgz_set_frozen_costs(FqGz* g, const FqCosts* in) {
    enc_t* e = (enc_t*)g;
    memcpy(e->litc, in->litc, sizeof e->litc); memcpy(e->lenc, in->lenc, sizeof e->lenc); memcpy(e->distc, in->distc, sizeof e->distc);
    e->have = 1; e->frozen = 1;
}

size_t fqgz_bound(size_t n) {
    size_t lb = libdeflate_gzip_compress_bound(NULL, n);
    size_t ours = 2 * n + 2048;
    return (lb > ours ? lb : ours) + 64;
}
void fqgz_set_mode(FqGz* g, int mode) {
    enc_t* e = (enc_t*)g;
    // effort 1 = fast (literal sequences, greedy quality), 2 = medium (+ lazy), 3 = full (+ sequence hashing)
    e->qhash = 1; e->seqhash = (mode >= 3); e->lazy = (mode >= 2);
}

size_t fqgz_compress(FqGz* g, const char* in, size_t n, char* out, size_t cap) {
    if (getenv("FASTP_DEBUG_FQ") && !((enc_t*)g)->have) fprintf(stderr, "FQENC %p seqhash=%d lazy=%d n=%zu\n", (void*)g, ((enc_t*)g)->seqhash, ((enc_t*)g)->lazy, n);
    if (cap < fqgz_bound(n)) return 0;
    return fq_gzip_impl((enc_t*)g, (const uint8_t*)in, n, (uint8_t*)out, cap);
}
