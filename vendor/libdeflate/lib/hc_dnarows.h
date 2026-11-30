/*
 * hc_dnarows.h - H8 (2026-11-17, Claude): exact "DNA rows" for the level-4
 * greedy search (max_search_depth 16, nice_len >= 16, hash4 order 16).
 *
 * Output is byte-identical to the hash-chain search by construction:
 *
 * A "DNA position" is a position p >= 1 whose 4 bytes are all A/C/G/T.  The 256
 * DNA 4-mers hash to 256 distinct hash4 buckets ("hot" buckets; checked when
 * the tables are built, rows are disabled otherwise).  Bucket 0, where
 * position 0 is filed (next_hashes start zeroed), is not hot.
 *
 * In ROWS mode DNA positions are not linked into hash4_tab/next_tab.  Each
 * 4-mer owns a row with its 16 most recent DNA positions; per entry it keeps a
 * 2-bit fingerprint of the 16 bytes starting there and vl = the number of
 * leading A/C/G/T bytes (<= 16).  Non-DNA positions stay in the chains; in a
 * hot bucket they are "colliders".  The stock chain of a hot bucket is the
 * merge, by position, of its row and its collider chain, so the stock walk
 * (first <= 16 nodes inside the window, newest first) is reproduced exactly by
 * dr_slow_walk().
 *
 * DNA search fast path (no in-window collider newer than the row's oldest
 * entry, max_len >= 16, nice_len >= 16): for a row entry c the common-prefix
 * length is L = min(lcp of fingerprints, vl_c, vl_p).  If L < vl_c or
 * vl_c != vl_p, the bytes at L differ (two different bases, or one base and
 * one non-base byte), so LCP(p, c) = L < 16 <= nice_len.  Otherwise
 * ("ambiguous") the slow walk runs.  The result is the stock rule: the newest
 * entry with the largest LCP, if it exceeds best_len.
 *
 * CHAINS mode (blocks that use hash3: min_len <= 3, and H6's min_len-4
 * members whose first word hashes to bucket 0) runs the unchanged stock code.
 * Switching modes rebuilds the first 16 in-window nodes of each hot bucket in
 * the other representation; deeper nodes are never visited again because
 * every later walk starts at a newer head and visits at most 16 nodes.
 */
#ifndef LIB_HC_DNAROWS_H
#define LIB_HC_DNAROWS_H

#include "hc_matchfinder.h"

#if defined(__aarch64__) && defined(__ARM_NEON)
#  include <arm_neon.h>
#  define DR_NEON 1
#else
#  define DR_NEON 0
#endif

#ifdef DR_STATS
#include <stdio.h>
static unsigned long long drs_fast, drs_slow_short, drs_slow_col, drs_slow_amb, drs_hototh, drs_r2c, drs_c2r, drs_skdna, drs_sknon, drs_skgen, drs_c2r_dna;
static unsigned long long drp_dna, drp_non, drp_gen, drp_gen_long, drp_gen_long_pos, drp_gen_dna, drp_gen_short;
__attribute__((destructor)) static void drs_print(void) {
	fprintf(stderr, "DR_STATS fast %llu slow(short %llu collider %llu ambiguous %llu) hot-nonDNA %llu rows->chains %llu chains->rows %llu (DNA entries %llu) skips dna %llu non %llu general %llu\n",
		drs_fast, drs_slow_short, drs_slow_col, drs_slow_amb, drs_hototh, drs_r2c, drs_c2r, drs_c2r_dna, drs_skdna, drs_sknon, drs_skgen);
	fprintf(stderr, "DR_POS fast-dna %llu non %llu general %llu (of which skips>40: %llu skips / %llu pos; skips<4: %llu; DNA bytes in general %llu)\n",
		drp_dna, drp_non, drp_gen, drp_gen_long, drp_gen_long_pos, drp_gen_short, drp_gen_dna);
}
#  define DRS(x) ((void)(x)++)
#else
#  define DRS(x) ((void)0)
#endif

#ifndef DR_MUT
#  define DR_MUT 0	/* mutation switch for fuzz validation only */
#endif
#define DR_NROWS	256
#define DR_SINK		DR_NROWS	/* row receiving masked inserts */

struct dnarow {
	u32 code[16];		/* bit-reversed 2-bit codes, base 0 in bits 31..30 */
	mf_pos_t pos[16];	/* base-relative position; INITVAL if empty */
	u8 vl[16];		/* leading A/C/G/T bytes at the entry, <= 16 */
	u8 pad[16];
};

struct dnarows {
	struct dnarow r[DR_NROWS + 1] MATCHFINDER_ALIGNED;
	u8 hd[DR_NROWS + 64];	/* slot of the newest entry of each row */
	u16 rhash[DR_NROWS];	/* hash4 bucket of each row's 4-mer */
	u8 hot[(1UL << HC_MATCHFINDER_HASH4_ORDER) / 8];
	u8 hrow[1UL << HC_MATCHFINDER_HASH4_ORDER];	/* hot bucket -> row */
	u8 ready;		/* 1: tables built and valid; 2: invalid */
};

/* base code of an A/C/G/T byte: (c >> 1) & 3 gives A=0, C=1, T=2, G=3 */
static const u8 dr_base_of_code[4] = { 'A', 'C', 'T', 'G' };

static void
dr_build_tables(struct dnarows *dr)
{
	u32 code, k;

	memset(dr->hot, 0, sizeof(dr->hot));
	for (code = 0; code < DR_NROWS; code++) {
		u8 s[4];
		u32 h;

		for (k = 0; k < 4; k++)
			s[k] = dr_base_of_code[(code >> (2 * k)) & 3];
		h = lz_hash(get_unaligned_le32(s), HC_MATCHFINDER_HASH4_ORDER);
		if (h == 0 || (dr->hot[h >> 3] & (1U << (h & 7)))) {
			dr->ready = 2;	/* collision: rows unusable */
			return;
		}
		dr->hot[h >> 3] |= (u8)(1U << (h & 7));
		dr->hrow[h] = (u8)code;
		dr->rhash[code] = (u16)h;
	}
	dr->ready = 1;
}

/*
 * Per-buffer precomputation.  pk holds 2 bits per input byte (byte i at bits
 * 2*(i%4) of pk[i/4]); vb holds 1 bit per input byte, set iff it is A/C/G/T.
 * Bytes at and beyond n count as non-bases.  pk needs n/4 + 32 bytes and vb
 * n/8 + 32 bytes.  Reads only in[0 .. n-1].
 */
static void
dr_prep(u8 *pk, u8 *vb, const u8 *in, size_t n)
{
	size_t i = 0;
#if DR_NEON
	static const u8 tt[32] = { [0] = 0xFF, [2] = 0xFF, [6] = 0xFF, [19] = 0xFF };
	static const u8 wb[16] = { 1, 2, 4, 8, 16, 32, 64, 128,
				   1, 2, 4, 8, 16, 32, 64, 128 };
	const uint8x16_t three = vdupq_n_u8(3), ca = vdupq_n_u8('A');
	const uint8x16_t w = vld1q_u8(wb);
	uint8x16x2_t t;

	t.val[0] = vld1q_u8(tt);
	t.val[1] = vld1q_u8(tt + 16);
	for (; i + 64 <= n; i += 64) {
		uint32x4_t y[4];
		uint8x16_t b[4];
		int k;

		for (k = 0; k < 4; k++) {
			const uint8x16_t v = vld1q_u8(in + i + 16 * k);
			const uint32x4_t x = vreinterpretq_u32_u8(
				vandq_u8(vshrq_n_u8(v, 1), three));

			y[k] = vsraq_n_u32(vsraq_n_u32(vsraq_n_u32(x, x, 6),
						       x, 12), x, 18);
			b[k] = vandq_u8(vqtbl2q_u8(t, vsubq_u8(v, ca)), w);
		}
		vst1q_u8(pk + i / 4, vuzp1q_u8(
			vreinterpretq_u8_u16(vuzp1q_u16(
				vreinterpretq_u16_u32(y[0]),
				vreinterpretq_u16_u32(y[1]))),
			vreinterpretq_u8_u16(vuzp1q_u16(
				vreinterpretq_u16_u32(y[2]),
				vreinterpretq_u16_u32(y[3])))));
		{
			const uint8x16_t x = vpaddq_u8(vpaddq_u8(b[0], b[1]),
						       vpaddq_u8(b[2], b[3]));
			vst1_u8(vb + i / 8, vget_low_u8(vpaddq_u8(x, x)));
		}
	}
#endif
	/* Remainder (and the whole buffer without NEON), plus 32 zero bytes. */
	memset(pk + i / 4, 0, (n - i) / 4 + 32);
	memset(vb + i / 8, 0, (n - i) / 8 + 32);
	for (; i < n; i++) {
		const u8 c = in[i];
		const u32 isb = (c == 'A') | (c == 'C') | (c == 'G') | (c == 'T');

		pk[i >> 2] |= (u8)(((c >> 1) & 3) << (2 * (i & 3)));
		vb[i >> 3] |= (u8)(isb << (i & 7));
	}
}

static forceinline u32
dr_code(const u8 *pk, size_t c)
{
	return (u32)(get_unaligned_le64(pk + (c >> 2)) >> (2 * (c & 3)));
}

static forceinline u32
dr_vlen(const u8 *vb, size_t c)
{
	const u64 v = get_unaligned_le64(vb + (c >> 3)) >> (c & 7);
	/* H8b: ~v is 0 when (c & 7) == 0 and 64 A/C/G/T bytes follow, and bsf64(0) is undefined.  The bit-63 sentinel
	 * caps t at 63 in that case only; the result is clamped to 16 below, so every value returned is unchanged. */
	const u32 t = bsf64(~v | ((u64)1 << 63));

	return t < 16 ? t : 16;
}

/*
 * H8c: number of A/C/G/T bytes among positions [a, a + n) (the dr_prep bitmap).
 * Used only by the per-block ROWS/CHAINS cost model, which changes speed, never
 * output.  dr_prep pads vb with 32 zero bytes, so the 8-byte loads stay in bounds.
 */
static forceinline u32
dr_count_dna(const u8 *vb, size_t a, size_t n)
{
	u32 c = 0;

	while (n) {
		const u32 k = n < 56 ? (u32)n : 56;
		const u64 w = get_unaligned_le64(vb + (a >> 3)) >> (a & 7);

		c += (u32)__builtin_popcountll(w & (((u64)1 << k) - 1));
		a += k;
		n -= k;
	}
	return c;
}

static forceinline u32
dr_rbit32(u32 v)
{
#if defined(__aarch64__) && (defined(__GNUC__) || defined(__clang__))
	__asm__("rbit %w0, %w1" : "=r"(v) : "r"(v));
	return v;
#else
	v = ((v >> 1) & 0x55555555) | ((v & 0x55555555) << 1);
	v = ((v >> 2) & 0x33333333) | ((v & 0x33333333) << 2);
	v = ((v >> 4) & 0x0F0F0F0F) | ((v & 0x0F0F0F0F) << 4);
	v = ((v >> 8) & 0x00FF00FF) | ((v & 0x00FF00FF) << 8);
	return (v >> 16) | (v << 16);
#endif
}

static forceinline void
dr_row_put(struct dnarows *dr, u32 code, mf_pos_t pos, u32 vl)
{
	const u32 r = code & 255;
	const u32 h = (dr->hd[r] + 1) & 15;

	dr->hd[r] = (u8)h;
	dr->r[r].code[h] = dr_rbit32(code);
	dr->r[r].pos[h] = pos;
	dr->r[r].vl[h] = (u8)vl;
}

static void
dr_rows_init(struct dnarows *dr)
{
	u32 r, i;

	for (r = 0; r <= DR_NROWS; r++) {
		for (i = 0; i < 16; i++)
			dr->r[r].pos[i] = MATCHFINDER_INITVAL;
		dr->hd[r] = 0;
	}
}

static forceinline void
dr_rows_slide(struct dnarows *dr)
{
	u32 r, i;

	for (r = 0; r < DR_NROWS; r++)
		for (i = 0; i < 16; i++) {
			const mf_pos_t v = dr->r[r].pos[i];

			dr->r[r].pos[i] = 0x8000 | (v & ~(v >> 15));
		}
}

/*
 * The stock walk over the merge of row r (newest first) and the collider chain
 * starting at cn: at most max_search_depth nodes > cutoff, newest first;
 * L = lz_extend(in_next, node, 0, max_len); update on L > best_len; stop when
 * best_len >= nice_len.
 */
static MAYBE_UNUSED __attribute__((noinline)) u32
dr_slow_walk(const struct hc_matchfinder *mf, const struct dnarows *dr,
	     const u8 *in_base, const u8 *in_next, u32 r, mf_pos_t cn,
	     mf_pos_t cutoff, u32 best_len, u32 max_len, u32 nice_len,
	     u32 max_search_depth, u32 *offset_ret)
{
	const u8 *best = in_next;
	const u32 hd = dr->hd[r];
	u32 ri = 0, depth;
	mf_pos_t rp = dr->r[r].pos[hd];

	if (best_len >= nice_len)
		goto out;
	for (depth = max_search_depth; depth; depth--) {
		mf_pos_t np;
		const u8 *m;
		u32 len;

		if (ri < 16 && rp > cn) {
			np = rp;
			ri++;
			rp = (ri < 16) ? dr->r[r].pos[(hd - ri) & 15] :
					 MATCHFINDER_INITVAL;
		} else {
			np = cn;
			if (np <= cutoff)
				break;
			cn = mf->next_tab[(u16)cn];
		}
		if (np <= cutoff)
			break;
		m = in_base + np;
		len = lz_extend(in_next, m, 0, max_len);
		if (len > best_len) {
			best_len = len;
			best = m;
			if (best_len >= nice_len)
				break;
		}
	}
out:
	*offset_ret = in_next - best;
	return best_len;
}

/*
 * ROWS-mode replacement of hc_matchfinder_longest_match_fast() (same contract;
 * 'in' is the start of the buffer, pk/vb its precomputation).
 */
static forceinline u32
hc_dr_longest_match(struct hc_matchfinder * const mf, struct dnarows * const dr,
		    const u8 * const pk, const u8 * const vb, const u8 * const in,
		    const u8 ** const in_base_p, const u8 * const in_next,
		    u32 best_len, const u32 max_len, const u32 nice_len,
		    const u32 max_search_depth, u32 * const next_hashes,
		    u32 * const offset_ret)
{
	u32 depth_remaining = max_search_depth;
	const u8 *best_matchptr = in_next;
	mf_pos_t cur_node4;
	u32 hash4, hot, vp = 0;
	const u8 *matchptr;
	u32 len;
	u32 cur_pos = in_next - *in_base_p;
	const u8 *in_base;
	mf_pos_t cutoff;
	const size_t pf = in_next - in;

	if (cur_pos == MATCHFINDER_WINDOW_SIZE) {
		hc_matchfinder_slide_window_noh3(mf);
		dr_rows_slide(dr);
		*in_base_p += MATCHFINDER_WINDOW_SIZE;
		cur_pos = 0;
	}
	in_base = *in_base_p;
	cutoff = cur_pos - MATCHFINDER_WINDOW_SIZE;

	if (unlikely(max_len < 5))
		goto out;

	hash4 = next_hashes[1];
	next_hashes[1] = lz_hash(get_unaligned_le32(in_next + 1),
				 HC_MATCHFINDER_HASH4_ORDER);
	prefetchw(&mf->hash4_tab[next_hashes[1]]);

	hot = (dr->hot[hash4 >> 3] >> (hash4 & 7)) & 1;
	if (hot && (vp = dr_vlen(vb, pf)) >= 4) {
		/* DNA search (pf >= 1: bucket 0 is not hot) */
		const u32 cl = dr_code(pk, pf);
		const u32 r = cl & 255;
		const u32 hd = dr->hd[r];
		const mf_pos_t hc4 = mf->hash4_tab[hash4];
		u32 res = best_len;
		u32 off = 0;

		if (unlikely(max_len < 16 || nice_len < 16 ||
			     best_len >= nice_len ||
			     (DR_MUT != 1 && hc4 > cutoff && hc4 > dr->r[r].pos[(hd + 1) & 15]))) {
		#ifdef DR_STATS
			if (max_len < 16 || nice_len < 16 || best_len >= nice_len) drs_slow_short++; else drs_slow_col++;
		#endif
			res = dr_slow_walk(mf, dr, in_base, in_next, r, hc4,
					   cutoff, best_len, max_len, nice_len,
					   max_search_depth, &off);
			goto put;
		}
#if DR_NEON
		{
			static const u8 iota_b[16] = { 0, 1, 2, 3, 4, 5, 6, 7,
				8, 9, 10, 11, 12, 13, 14, 15 };
			static const u8 gath_b[16] = { 0, 4, 8, 12, 16, 20, 24,
				28, 32, 36, 40, 44, 48, 52, 56, 60 };
			const struct dnarow * const row = &dr->r[r];
			const uint32x4_t cp = vdupq_n_u32(dr_rbit32(cl));
			uint8x16x4_t z;
			uint8x16_t lb, vl, vpp, l, valid, amb, s;
			int16x8_t ct;
			u32 mx;

			z.val[0] = vreinterpretq_u8_u32(vclzq_u32(veorq_u32(
					vld1q_u32(row->code), cp)));
			z.val[1] = vreinterpretq_u8_u32(vclzq_u32(veorq_u32(
					vld1q_u32(row->code + 4), cp)));
			z.val[2] = vreinterpretq_u8_u32(vclzq_u32(veorq_u32(
					vld1q_u32(row->code + 8), cp)));
			z.val[3] = vreinterpretq_u8_u32(vclzq_u32(veorq_u32(
					vld1q_u32(row->code + 12), cp)));
			lb = vshrq_n_u8(vqtbl4q_u8(z, vld1q_u8(gath_b)), 1);
			vl = vld1q_u8(row->vl);
			vpp = vdupq_n_u8((u8)vp);
			l = vminq_u8(lb, vminq_u8(vl, vpp));
			ct = vdupq_n_s16(cutoff);
			valid = vuzp1q_u8(
				vreinterpretq_u8_u16(vcgtq_s16(vld1q_s16(row->pos), ct)),
				vreinterpretq_u8_u16(vcgtq_s16(vld1q_s16(row->pos + 8), ct)));
			amb = vandq_u8(vandq_u8(vceqq_u8(l, vl),
						vceqq_u8(vl, vpp)), valid);
			if (unlikely(DR_MUT != 4 && vmaxvq_u8(amb) != 0)) {
				DRS(drs_slow_amb);
				res = dr_slow_walk(mf, dr, in_base, in_next, r,
						   hc4, cutoff, best_len, max_len,
						   nice_len, max_search_depth,
						   &off);
				goto put;
			}
			s = vandq_u8(l, valid);
			mx = vmaxvq_u8(s);
			DRS(drs_fast);
			if (mx > best_len) {
				const uint8x16_t rank = vandq_u8(vsubq_u8(
					vdupq_n_u8((u8)hd), vld1q_u8(iota_b)),
					vdupq_n_u8(15));
				const u32 mr = vminvq_u8(vornq_u8(rank,
					vceqq_u8(s, vdupq_n_u8((u8)mx))));

				off = cur_pos - (u32)(s32)row->pos[(hd - mr) & 15];
				res = mx;
			}
		}
#else
		res = dr_slow_walk(mf, dr, in_base, in_next, r, hc4, cutoff,
				   best_len, max_len, nice_len,
				   max_search_depth, &off);
#endif
	put:
		dr_row_put(dr, cl, (mf_pos_t)cur_pos, vp);
		*offset_ret = off;
		return res;
	}

	/* Non-DNA position: chain insert as stock. */
	cur_node4 = mf->hash4_tab[hash4];
	mf->hash4_tab[hash4] = cur_pos;
	mf->next_tab[cur_pos] = cur_node4;

	if (unlikely(hot))	/* collider search: merged walk */
		return DRS(drs_hototh), dr_slow_walk(mf, dr, in_base, in_next, dr->hrow[hash4],
				    cur_node4, cutoff, best_len, max_len,
				    nice_len, max_search_depth, offset_ret);

	if (cur_node4 <= cutoff || best_len >= nice_len)
		goto out;

	if (likely(max_len >= 16 && nice_len >= 16)) {
		const u64 w0 = get_unaligned_le64(in_next);
		const u64 w1 = get_unaligned_le64(in_next + 8);
		const u16 * const nt = (const u16 *)mf->next_tab;
		size_t raw = (u16)cur_node4;

		for (;;) {
			u64 x0, x1, x;
			u32 add;

			matchptr = in_base + (mf_pos_t)raw;
			x0 = get_unaligned_le64(matchptr) ^ w0;
			x1 = get_unaligned_le64(matchptr + 8) ^ w1;
			raw = nt[raw];
		#if defined(__GNUC__)
			__asm__("" : "+r"(raw));
		#endif
			if (unlikely((x0 | x1) == 0)) {
				len = lz_extend(in_next, matchptr, 16, max_len);
				if (len > best_len) {
					best_len = len;
					best_matchptr = matchptr;
					if (best_len >= nice_len)
						goto out;
				}
			} else {
				x = x0 ? x0 : x1;
				add = x0 ? 0 : 8;
				len = add + ((u32)__builtin_ctzll(x) >> 3);
				best_matchptr = (len > best_len) ?
						matchptr : best_matchptr;
				best_len = (len > best_len) ? len : best_len;
			}
			if ((mf_pos_t)raw <= cutoff || !--depth_remaining)
				goto out;
		}
	}

	for (;;) {
		matchptr = &in_base[cur_node4];
		len = lz_extend(in_next, matchptr, 0, max_len);
		if (len > best_len) {
			best_len = len;
			best_matchptr = matchptr;
			if (best_len >= nice_len)
				goto out;
		}
		cur_node4 = mf->next_tab[(u16)cur_node4];
		if (cur_node4 <= cutoff || !--depth_remaining)
			goto out;
	}
out:
	*offset_ret = in_next - best_matchptr;
	return best_len;
}

/* One position of the general skip path. */
static forceinline void
dr_insert_one(struct hc_matchfinder *mf, struct dnarows *dr, const u8 *pk,
	      const u8 *vb, const u8 *in, size_t pf, u32 cur_pos)
{
	const u32 vl = dr_vlen(vb, pf);

	if (vl >= 4) {
		dr_row_put(dr, dr_code(pk, pf), (mf_pos_t)cur_pos, vl);
	} else {
		const u32 h = lz_hash(get_unaligned_le32(in + pf),
				      HC_MATCHFINDER_HASH4_ORDER);

		mf->next_tab[cur_pos] = mf->hash4_tab[h];
		mf->hash4_tab[h] = cur_pos;
	}
}

/*
 * ROWS-mode replacement of hc_matchfinder_skip_bytes_noh3() (same contract).
 * Positions are filed exactly as the search files them.
 */
static forceinline void
hc_dr_skip_bytes(struct hc_matchfinder * const mf, struct dnarows * const dr,
		 const u8 * const pk, const u8 * const vb, const u8 * const in,
		 const u8 ** const in_base_p, const u8 *in_next,
		 const u8 * const in_end, const u32 count,
		 u32 * const next_hashes)
{
	u32 cur_pos;
	size_t pf;
	u32 hash4;

	if (unlikely(count + 5 > in_end - in_next))
		return;

	cur_pos = in_next - *in_base_p;
	pf = in_next - in;

	if (likely(count >= 4 && count <= 40 &&
		   cur_pos + count + 10 <= MATCHFINDER_WINDOW_SIZE &&
		   (size_t)(in_end - in_next) >= 14)) {
		const u64 w = get_unaligned_le64(vb + (pf >> 3)) >> (pf & 7);
		const u64 d = w & (w >> 1) & (w >> 2) & (w >> 3);
		const u64 cm = ((u64)1 << count) - 1;

		if ((d & cm) == cm) {
			/* All DNA.  Slots 4 and 5 are filled with a fixed trip
			 * count; masked ones rewrite hd unchanged and write the
			 * sink row.  */
			const u64 W = get_unaligned_le64(pk + (pf >> 2)) >>
				      (2 * (pf & 3));
			/* H8b: bit-63 sentinel, as in dr_vlen(): ~w is 0 when
			 * (pf & 7) == 0 and 64 A/C/G/T bytes follow.  e is only
			 * used as min(e - k, 16) with k < 40, so capping it at 63
			 * changes no value.  */
			const u32 e = bsf64(~w | ((u64)1 << 63));
			u32 k;

		#define DR_RINS(K, COND)					\
		{								\
			const u32 code_ = (u32)(W >> (2 * (K)));		\
			const u32 rr_ = code_ & 255;				\
			const int c_ = (COND);					\
			const u32 o_ = dr->hd[rr_];				\
			const u32 n_ = c_ ? ((o_ + 1) & 15) : o_;		\
			const u32 r_ = c_ ? rr_ : DR_SINK;			\
			const u32 h_ = c_ ? n_ : 0;				\
			const u32 t_ = e - (K) + (DR_MUT == 5);			\
			dr->hd[rr_] = (u8)n_;					\
			dr->r[r_].code[h_] = dr_rbit32(code_);			\
			dr->r[r_].pos[h_] = (mf_pos_t)(cur_pos + (K));		\
			dr->r[r_].vl[h_] = (u8)(t_ < 16 ? t_ : 16);		\
		}
			DRS(drs_skdna);
#ifdef DR_STATS
			drp_dna += count;
#endif
			DR_RINS(0, 1) DR_RINS(1, 1) DR_RINS(2, 1) DR_RINS(3, 1)
			DR_RINS(4, count > 4) DR_RINS(5, count > 5)
		#undef DR_RINS
			for (k = 6; k < count; k++) {
				const u32 t = e - k;

				dr_row_put(dr, dr_code(pk, pf + k),
					   (mf_pos_t)(cur_pos + k),
					   t < 16 ? t : 16);
			}
			goto done;
		}
		if ((d & cm) == 0) {
			/* No DNA: libdeflate's layout (4 + 6 masked + rest). */
			u32 j;

			DRS(drs_sknon);
#ifdef DR_STATS
			drp_non += count;
#endif
			hash4 = next_hashes[1];
			for (j = 0; j < 4; j++) {
				mf->next_tab[cur_pos + j] = mf->hash4_tab[hash4];
				mf->hash4_tab[hash4] = cur_pos + j;
				hash4 = lz_hash(get_unaligned_le32(in_next + j + 1),
						HC_MATCHFINDER_HASH4_ORDER);
			}
			for (; j < 10; j++) {
				const mf_pos_t head = mf->hash4_tab[hash4];

				mf->next_tab[cur_pos + j] = head;
				mf->hash4_tab[hash4] =
					(j < count) ? (mf_pos_t)(cur_pos + j) : head;
				hash4 = lz_hash(get_unaligned_le32(in_next + j + 1),
						HC_MATCHFINDER_HASH4_ORDER);
			}
			for (; j < count; j++) {
				mf->next_tab[cur_pos + j] = mf->hash4_tab[hash4];
				mf->hash4_tab[hash4] = cur_pos + j;
				hash4 = lz_hash(get_unaligned_le32(in_next + j + 1),
						HC_MATCHFINDER_HASH4_ORDER);
			}
			goto done;
		}
	}
#ifndef H10_SEGSKIP
#define H10_SEGSKIP 1
#endif
#if H10_SEGSKIP
	/*
	 * H10: segmented general skip.  The same inserts as the per-position loop
	 * below (dr_insert_one: a DNA position, i.e. 4 A/C/G/T bytes from it, goes
	 * to its row with dr_code/dr_vlen; any other position to its hash4 chain),
	 * in the same increasing position order, with the window slide at the same
	 * point.  Only the classification changes: whole runs of DNA / non-DNA
	 * positions are taken from the dr_prep bitmap (52 positions per load, so the
	 * 4-byte test at j+3 <= 54 stays inside the >= 57 valid bits), instead of a
	 * data-dependent branch per position.
	 */
	{
		u32 left = count;

		DRS(drs_skgen);
#ifdef DR_STATS
		drp_gen += count; if (count > 40) { drp_gen_long++; drp_gen_long_pos += count; } if (count < 4) drp_gen_short++;
#endif
		while (left) {
			u32 n, j;

			if (cur_pos == MATCHFINDER_WINDOW_SIZE) {
				hc_matchfinder_slide_window_noh3(mf);
				dr_rows_slide(dr);
				*in_base_p += MATCHFINDER_WINDOW_SIZE;
				cur_pos = 0;
			}
			n = left < 52 ? left : 52;
			if (n > MATCHFINDER_WINDOW_SIZE - cur_pos)
				n = MATCHFINDER_WINDOW_SIZE - cur_pos;
			{
				const u64 w = get_unaligned_le64(vb + (pf >> 3)) >> (pf & 7);
				const u64 m = w & (w >> 1) & (w >> 2) & (w >> 3) &
					      (((u64)1 << n) - 1);

				for (j = 0; j < n; ) {
					const u64 rest = m >> j;
					u32 run;

					if (rest & 1) {
						run = (u32)bsf64(~rest);	/* ~rest != 0: bits >= n are 0 in m */
						if (run > n - j) run = n - j;
						for (u32 t = 0; t < run; t++)
							dr_row_put(dr, dr_code(pk, pf + j + t),
								   (mf_pos_t)(cur_pos + j + t),
								   dr_vlen(vb, pf + j + t));
					} else {
						run = rest ? (u32)bsf64(rest) : n - j;
						if (run > n - j) run = n - j;
						for (u32 t = 0; t < run; t++) {
							const u32 h = lz_hash(get_unaligned_le32(in + pf + j + t),
									      HC_MATCHFINDER_HASH4_ORDER);

							mf->next_tab[cur_pos + j + t] = mf->hash4_tab[h];
							mf->hash4_tab[h] = cur_pos + j + t;
						}
					}
					j += run;
				}
			}
			pf += n;
			cur_pos += n;
			left -= n;
		}
		goto done;
	}
#endif
	DRS(drs_skgen);
#ifdef DR_STATS
	drp_gen += count; if (count > 40) { drp_gen_long++; drp_gen_long_pos += count; } if (count < 4) drp_gen_short++;
	{ size_t a = pf, n = count; while (n) { const u32 k = n < 56 ? (u32)n : 56; drp_gen_dna += (u32)__builtin_popcountll((get_unaligned_le64(vb + (a >> 3)) >> (a & 7)) & (((u64)1 << k) - 1)); a += k; n -= k; } }
#endif
	{
		u32 k;

		for (k = 0; k < count; k++, pf++, cur_pos++) {
			if (cur_pos == MATCHFINDER_WINDOW_SIZE) {
				hc_matchfinder_slide_window_noh3(mf);
				dr_rows_slide(dr);
				*in_base_p += MATCHFINDER_WINDOW_SIZE;
				cur_pos = 0;
			}
			dr_insert_one(mf, dr, pk, vb, in, pf, cur_pos);
		}
	}
done:
	hash4 = lz_hash(get_unaligned_le32(in_next + count),
			HC_MATCHFINDER_HASH4_ORDER);
	prefetchw(&mf->hash4_tab[hash4]);
	next_hashes[1] = hash4;
}

/*
 * Leave ROWS mode: rebuild the first 16 in-window nodes of every hot bucket's
 * stock chain (merge of row and colliders) in hash4_tab/next_tab.
 */
static void
dr_rows_to_chains(struct hc_matchfinder *mf, const struct dnarows *dr,
		  mf_pos_t cutoff)
{
	u32 r;

	DRS(drs_r2c);
	if (DR_MUT == 3) return;
	for (r = 0; r < DR_NROWS; r++) {
		const u32 h = dr->rhash[r];
		const u32 hd = dr->hd[r];
		mf_pos_t m[16];
		u32 k = 0, ri = 0, i;
		mf_pos_t rp = dr->r[r].pos[hd];
		mf_pos_t cn = mf->hash4_tab[h];

		while (k < 16) {
			mf_pos_t np;

			if (ri < 16 && rp > cn) {
				np = rp;
				ri++;
				rp = (ri < 16) ? dr->r[r].pos[(hd - ri) & 15] :
						 MATCHFINDER_INITVAL;
			} else {
				np = cn;
				if (np <= cutoff)
					break;
				cn = mf->next_tab[(u16)cn];
			}
			if (np <= cutoff)
				break;
			m[k++] = np;
		}
		mf->hash4_tab[h] = k ? m[0] : MATCHFINDER_INITVAL;
		for (i = 0; i + 1 < k; i++)
			mf->next_tab[(u16)m[i]] = m[i + 1];
		if (k)
			mf->next_tab[(u16)m[k - 1]] = MATCHFINDER_INITVAL;
	}
}

/*
 * Enter ROWS mode: split the first 16 in-window nodes of every hot bucket's
 * chain into its row (DNA positions) and a relinked collider chain.
 */
static void
dr_chains_to_rows(struct hc_matchfinder *mf, struct dnarows *dr,
		  const u8 *pk, const u8 *vb, size_t base_off, mf_pos_t cutoff)
{
	u32 r;

	DRS(drs_c2r);
	for (r = 0; r < DR_NROWS; r++) {
		const u32 h = dr->rhash[r];
		mf_pos_t dn[16], cl[16];
		u32 kd = 0, kc = 0, k = 0, i;
		mf_pos_t n = mf->hash4_tab[h];

		while (k < 16 && n > cutoff) {
			const size_t a = base_off + (size_t)(s32)n;

			if (dr_vlen(vb, a) >= 4)
				dn[kd++] = n;
			else
				cl[kc++] = n;
			k++;
			n = mf->next_tab[(u16)n];
		}
		for (i = 0; i < 16; i++)
			dr->r[r].pos[i] = MATCHFINDER_INITVAL;
		dr->hd[r] = kd ? (u8)(kd - 1) : 0;
	#ifdef DR_STATS
		drs_c2r_dna += kd;
	#endif
		for (i = 0; i < kd; i++) {	/* newest at slot kd-1 */
			const u32 s = kd - 1 - i;
			const size_t a = base_off + (size_t)(s32)dn[i];
			const u32 code = dr_code(pk, a);

			dr->r[r].code[s] = dr_rbit32(code);
			dr->r[r].pos[s] = dn[i];
			dr->r[r].vl[s] = (u8)dr_vlen(vb, a);
		}
		if (DR_MUT == 2) continue;
		mf->hash4_tab[h] = kc ? cl[0] : MATCHFINDER_INITVAL;
		for (i = 0; i + 1 < kc; i++)
			mf->next_tab[(u16)cl[i]] = cl[i + 1];
		if (kc)
			mf->next_tab[(u16)cl[kc - 1]] = MATCHFINDER_INITVAL;
	}
}

#endif /* LIB_HC_DNAROWS_H */
