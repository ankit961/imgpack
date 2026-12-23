/* imgpack.c -- lossless JPEG repacker
 *
 * Makes a baseline JPEG smaller and gives back the identical file, byte for byte.
 * See imgpack.h for the API.
 *
 * How it works
 *   1. Undo the JPEG's Huffman coding to get the quantized DCT coefficients.
 *   2. Split the image into horizontal bands. Each band is coded on its own, so bands run
 *      on separate threads. The number of bands depends only on the image size and the level,
 *      so the output is the same on every device and with any thread count.
 *   3. Within a band, re-code the coefficients block by block:
 *        - how many of the inner 7x7 coefficients are nonzero, then those coefficients, with
 *          contexts from the neighbouring blocks and from the block itself;
 *        - then the top row and left column, each predicted from the neighbour's touching
 *          pixel row (1-D DCT edge matching), which also predicts their signs;
 *        - then DC, predicted so the block's border rows match the neighbours' on average.
 *      Two levels share this structure and differ in the coding:
 *        fast: a coefficient's size is one 16-way symbol, coded with the average of two adaptive
 *              tables by an rANS coder. Decoding a symbol takes no division and no branch on its value.
 *        max:  every decision is a single bit, predicted by about ten hashed estimates, two mixers
 *              and two correction maps, and coded by a binary arithmetic coder.
 *   4. The decoder mirrors this, then re-applies the original Huffman tables, again one
 *      band per thread, and checks a CRC-32 of the whole file.
 *   Files it cannot rebuild exactly (progressive or arithmetic JPEG, damaged scans, non-JPEG
 *   data) are stored unchanged, so every input round-trips. A second JPEG appended to the
 *   first (gain map, depth map) is repacked too.
 *
 * The ideas are established ones, combined: block-edge prediction and band threading as in
 * Dropbox's Lepton (after Lakhani), context mixing as in the PAQ/lpaq family, adaptive
 * multi-symbol tables as in AV1, and rANS (Duda) with word-wise renormalization and
 * interleaved states as in Giesen's ryg_rans.
 *
 * Integer arithmetic only, so encoder and decoder agree on any CPU. The NEON (64-bit ARM) and
 * SSE2 (x86-64) paths compute exactly what the plain C path does (-DIMGPACK_NO_SIMD selects it;
 * other CPUs use it automatically). Assumes arithmetic right shift of negative integers
 * (true for clang, gcc and MSVC on ARM and x86).
 *
 * build: cc -O2 -c imgpack.c            (add -DIMGPACK_NO_THREADS where pthreads is missing)
 *
 * Container: "IMP4" | u32 original length | u32 crc32 | chunks          (integers little-endian)
 *   chunk 0: u32 length, raw bytes
 *   chunk 1: u32 header length, JPEG header bytes (SOI..SOS), u8 final pad bits,
 *            u8 flags (bit 0: pad bit used before restart markers, bits 1-2: level), u8 number of bands,
 *            per band: u32 coded length, u8 bits already used in the band's first scan byte, u8 those bits,
 *            then the coded bands (max level: one arithmetic-coded stream each; fast level: see there)
 *
 * The switches below (MIX2, GRAD, ...) each turn one modelling idea of the max level on or
 * off at build time, e.g. -DGRAD=0, so its effect can be measured.
 */
#include "imgpack.h"
#include <stdlib.h>
#include <string.h>
#ifndef IMGPACK_NO_THREADS
#include <pthread.h>
#include <unistd.h>
#endif
#ifdef IMGPACK_STATS
#include <math.h>
#endif
#if !defined(IMGPACK_NO_SIMD) && defined(__aarch64__)
#include <arm_neon.h>
#define IMGPACK_NEON 1
#elif !defined(IMGPACK_NO_SIMD) && (defined(__SSE2__) || defined(_M_X64))
#include <emmintrin.h>
#define IMGPACK_SSE2 1
#endif

#ifdef IMGPACK_TEST_ALLOC         /* test builds only: make the Nth allocation fail */
long imgpack_test_fail_at = 0;
static long g_alloc_n = 0;
static int t_fail(void) { return __sync_add_and_fetch(&g_alloc_n, 1) == imgpack_test_fail_at; }
static void *t_malloc(size_t n) { return t_fail() ? NULL : malloc(n); }
static void *t_calloc(size_t a, size_t b) { return t_fail() ? NULL : calloc(a, b); }
static void *t_realloc(void *p, size_t n) { return t_fail() ? NULL : realloc(p, n); }
#define malloc t_malloc
#define calloc t_calloc
#define realloc t_realloc
#endif

typedef uint8_t u8; typedef uint16_t u16; typedef uint32_t u32; typedef uint64_t u64;
typedef int16_t i16; typedef int32_t i32; typedef int64_t i64;
typedef struct { u16 c[16]; } Cdf;      /* fast level: 15 cumulative chances out of 32768, then 0x8000 + hit counter */

#if defined(__GNUC__) || defined(__clang__)
#define FINL static inline __attribute__((always_inline))
#define NOINL __attribute__((noinline))
#define UNLIKELY(x) __builtin_expect(!!(x), 0)
#else
#define FINL static inline
#define NOINL
#define UNLIKELY(x) (x)
#endif

#ifndef TBITS
#define TBITS 18            /* max level: log2 of slots per context table (12 tables of 1 MB per thread) */
#endif
#ifndef MIXLR
#define MIXLR 7             /* mixer learning rate */
#endif
#ifndef LIMIT
#define LIMIT 1023          /* adaptation limit of a context slot */
#endif
#ifndef APMRATE
#define APMRATE 7
#endif
#ifndef W0
#define W0 16384            /* initial mixer weight, 65536 = 1.0 */
#endif
#ifndef EERR
#define EERR 1              /* edge contexts: how wrong the same prediction was in the neighbours */
#endif
#ifndef IADJ
#define IADJ 1              /* inner contexts: neighbours' energy at adjacent frequencies */
#endif
#ifndef FLR
#define FLR 2               /* final mixer learning rate */
#endif
#ifndef MIX2
#define MIX2 1              /* second weight set + final mixer */
#endif
#ifndef ECP
#define ECP 1               /* edge-count contexts from predictions */
#endif
#ifndef MPRED
#define MPRED 1             /* low bits of edge coefficients see the prediction */
#endif
#ifndef GRAD
#define GRAD 1              /* second, gradient-extrapolated edge prediction */
#endif
#ifndef ICX
#define ICX 1               /* extra inner-coefficient context */
#endif
#define PB 15               /* fast level: chances are out of 1 << PB */
#define PTOT (1u << PB)
#define RANS_L (1u << 16)   /* fast level: a coder state stays within RANS_L .. 2^32 - 1 */
#define FCNT 127            /* fast level: a hit counter stops here */
#ifndef REC_CAP
#define REC_CAP (1u << 19)  /* fast level, packing: symbols buffered per chunk (2 MB per thread) */
#endif
#define MAXSYM 768          /* fast level: more symbols than one block can produce (710) */
#ifndef WARM
#define WARM 512            /* fast level: blocks per component and band during which tables are seeded from pooled statistics */
#endif
#define TAILB 2048          /* fast level: more bytes than one block can read (2 per symbol and a chunk header) */
#ifndef IMGPACK_RECIP        /* fast level, packing: 0 divides directly, 1 multiplies by a reciprocal (for CPUs that divide slowly) */
#if defined(__aarch64__) || defined(__x86_64__) || defined(_M_X64)
#define IMGPACK_RECIP 0
#else
#define IMGPACK_RECIP 1
#endif
#endif
#define NI 12               /* max level: most mixer inputs */
#define NSEL 1024           /* max level: mixer weight sets */
#define NSEL2 2048
#define NAPM 2048           /* max level: APM contexts */
#ifndef BAND_BLOCKS
#define BAND_BLOCKS 64000   /* give each band at least about this many 8x8 blocks (4 bands at 12 megapixels) */
#endif
#ifndef MAX_BANDS
#define MAX_BANDS 16
#endif
#ifndef IMGPACK_MAX_BLOCKS
#define IMGPACK_MAX_BLOCKS (1u << 22)   /* larger images are stored unchanged (about 170 megapixels at 4:2:0) */
#endif
#define HB 11               /* bits resolved by the first Huffman lookup */

enum { CAT_NZ7, CAT_NZE, CAT_IZ, CAT_IE, CAT_IM, CAT_IS, CAT_EZ, CAT_EE, CAT_EM, CAT_ES,
       CAT_DZ, CAT_DE, CAT_DM, CAT_DS, NCAT };
#ifdef IMGPACK_STATS
const char *imgpack_stat_name[NCAT] = { "count 7x7", "count edges", "7x7 zero flags", "7x7 size", "7x7 low bits",
  "7x7 signs", "edge zero flags", "edge size", "edge low bits", "edge signs", "DC zero", "DC size", "DC low bits", "DC sign" };
double imgpack_stat_cost[NCAT]; unsigned imgpack_stat_cnt[NCAT];
#endif

#define SEL_NZ7 0
#define SEL_NZE 18
#define SEL_I   36
#define SEL_E   192
#define SEL_D   384
#define SEL_M   576
#define SEL_S   624
#define APM_NZ7 0
#define APM_NZE 192
#define APM_I   240
#define APM_E   1008
#define APM_D   1200
#define APM_M   1392
#define APM_S   1440
#define SEL2_NZ7 0
#define SEL2_NZE 192
#define SEL2_I   240
#define SEL2_E   1008
#define SEL2_D   1272
#define SEL2_M   1428
#define SEL2_S   1452

/* ---------- constant tables ---------- */
static const u8 ZZ[64] = {
   0,  1,  8, 16,  9,  2,  3, 10, 17, 24, 32, 25, 18, 11,  4,  5,
  12, 19, 26, 33, 40, 48, 41, 34, 27, 20, 13,  6,  7, 14, 21, 28,
  35, 42, 49, 56, 57, 50, 43, 36, 29, 22, 15, 23, 30, 37, 44, 51,
  58, 59, 52, 45, 38, 31, 39, 46, 53, 60, 61, 54, 47, 55, 62, 63 };
static const i32 MK[8] = { 1024, 1420, 1338, 1204, 1024, 805, 554, 283 };    /* 1024*sqrt2*cos(k*pi/16) */
static const i32 MG[8] = { 1024, 1528, 1730, 1947, 2048, 1917, 1500, 826 };    /* same, for linear extrapolation */
static const i32 WD[8] = { 1024, 1474, 1534, 1576, 1536, 1361, 1027, 555 };    /* halfway between the two, used for DC */
static const i16 ZB[64] = { 0 };
static u8 INT7[49], ZINV[64];
static i16 STRETCH[4096], SQ[4096], SQC[4096];
static u8 LG[4097];
static i32 RECIP[1024];
static u32 CRCT[8][256];
/* fast level */
static u8 ZI7[49], DUPA[49], ADJT[49];              /* per inner position: zigzag index, where its symbol is copied to, whether it touches the top row / left column */
static u8 LK12[50], LB5[50], WQT[34], PBT[18], TQT[66], TLT[10], ACS[64], DCS[16];   /* context buckets; small magnitudes to symbols */
static u8 RT[128];                                   /* adaptation shift for each hit count */
#if defined(IMGPACK_NEON)
static i16 RTV[128][8];                              /* the same, negated and spread over a vector */
#endif
static i16 TG[16][16];                               /* the table a symbol pulls toward: all chance on it, a sliver left for the others */
static u64 ZM_INNER, ZM_ROW, ZM_COL;                 /* zigzag-index masks of the inner 7x7, the top row and the left column */
#if IMGPACK_RECIP
static u32 RCP[PTOT + 1];
#endif
#define SQUASH(d) ((int)SQ[(d) + 2048])

static inline int iabs(int x) { return x < 0 ? -x : x; }
static inline int imin(int a, int b) { return a < b ? a : b; }
static inline int sg3(int x) { return x < 0 ? 0 : (x > 0 ? 2 : 1); }
static inline int rel3(int x, int ref) { return x == 0 ? 1 : (((x < 0) == ref) ? 2 : 0); }
static inline int lgq(int x) { return LG[x > 4096 ? 4096 : x]; }
static inline i32 clamp15(i64 x) { return x > 32767 ? 32767 : (x < -32767 ? -32767 : (i32)x); }
static inline i64 rdiv(i64 a, i64 b) { return (a >= 0 ? a + b / 2 : a - b / 2) / b; }
static inline int bitlen(u32 a)
{
#if defined(__GNUC__) || defined(__clang__)
  return a ? 32 - __builtin_clz(a) : 0;
#else
  int s = 0;
  while (a >> s) s++;
  return s;
#endif
}
static inline u32 H4(u32 id, u32 a, u32 b, u32 c, u32 d)
{
  u32 h = (id + 1) * 0x9E3779B1u;
  h = (h ^ a) * 0x01000193u; h = (h ^ b) * 0x01000193u;
  h = (h ^ c) * 0x01000193u; h = (h ^ d) * 0x01000193u;
  return h ^ (h >> 15);
}

#if defined(IMGPACK_SSE2)
static inline int ctz32(u32 a)          /* a must not be 0 */
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctz(a);
#else
  int n = 0;
  while (!((a >> n) & 1)) n++;
  return n;
#endif
}
#endif
static inline int ctz64(u64 a)          /* a must not be 0 */
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_ctzll(a);
#else
  int n = 0;
  while (!((a >> n) & 1)) n++;
  return n;
#endif
}
static inline int popcount64(u64 a)
{
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_popcountll(a);
#else
  int n = 0;
  while (a) { a &= a - 1; n++; }
  return n;
#endif
}

static int squash_calc(int d)
{
  static const int t[33] = { 1, 2, 3, 6, 10, 16, 27, 45, 73, 120, 194, 310, 488, 747, 1101, 1546, 2047, 2549, 2994,
    3348, 3607, 3785, 3901, 3975, 4024, 4050, 4068, 4079, 4085, 4089, 4092, 4093, 4094 };
  if (d > 2047) return 4095;
  if (d < -2047) return 0;
  const int w = d & 127;
  d = (d >> 7) + 16;
  return (t[d] * (128 - w) + t[d + 1] * w + 64) >> 7;
}

static void init_tables(void)
{
  int pi = 0;
  for (int x = -2047; x <= 2047; x++) { const int v = squash_calc(x); for (int i = pi; i <= v; i++) STRETCH[i] = (i16)x; pi = v + 1; }
  for (int i = pi; i < 4096; i++) STRETCH[i] = 2047;
  for (int d = -2048; d < 2048; d++) { const int v = squash_calc(d); SQ[d + 2048] = (i16)v; SQC[d + 2048] = (i16)(v < 1 ? 1 : v); }
  for (int x = 0; x <= 4096; x++) {
    if (x < 5) { LG[x] = (u8)x; continue; }
    int t = x - 1, fl = 0;
    while ((t >> (fl + 1)) != 0) fl++;
    LG[x] = (u8)(5 + 2 * (fl - 2) + ((t >> (fl - 1)) & 1));
  }
  for (int n = 0; n < 1024; n++) RECIP[n] = 131072 / (2 * n + 3);
  int k = 0;
  for (int i = 0; i < 64; i++) ZINV[ZZ[i]] = (u8)i;
  for (int i = 1; i < 64; i++) { const int n = ZZ[i]; if ((n >> 3) && (n & 7)) INT7[k++] = (u8)n; }
  for (u32 i = 0; i < 256; i++) { u32 c = i; for (int b = 0; b < 8; b++) c = (c & 1) ? 0xEDB88320u ^ (c >> 1) : c >> 1; CRCT[0][i] = c; }
  for (int t = 1; t < 8; t++) for (int i = 0; i < 256; i++) CRCT[t][i] = (CRCT[t - 1][i] >> 8) ^ CRCT[0][CRCT[t - 1][i] & 255];
  /* fast level */
  for (int i = 0; i < 49; i++) {
    const int n = INT7[i], u = n & 7, v = n >> 3;
    ZI7[i] = ZINV[n];
    ADJT[i] = (u8)((v == 1) | ((u == 1) << 4));
    DUPA[i] = 64;                                      /* 64: nowhere */
    if (u == 1 && v < 7) DUPA[i] = (u8)((v + 1) * 8);  /* stands in for the missing left neighbour of the position below */
    else if (v == 1 && u < 7) DUPA[i] = (u8)(u + 1);   /* or for the missing upper neighbour of the position to the right */
  }
  for (int i = 1; i < 64; i++) {
    const int n = ZZ[i];
    if ((n >> 3) && (n & 7)) ZM_INNER |= (u64)1 << i; else if (n < 8) ZM_ROW |= (u64)1 << i; else ZM_COL |= (u64)1 << i;
  }
  for (int x = 0; x < 50; x++) { LK12[x] = (u8)(LG[x] * 12); LB5[x] = (u8)(x <= 2 ? (x ? x - 1 : 0) : (x <= 4 ? 2 : (x <= 8 ? 3 : 4))); }
  for (int x = 0; x < 34; x++) WQT[x] = (u8)imin(LG[x], 11);
  for (int x = 0; x < 18; x++) PBT[x] = (u8)(1 + imin(LG[x], 9));
  for (int x = 0; x < 66; x++) TQT[x] = (u8)imin(LG[x], 13);
  for (int x = 0; x < 10; x++) TLT[x] = (u8)imin(LG[x], 7);
  for (int a = 0; a < 64; a++) { const int e = bitlen((u32)a); ACS[a] = (u8)(a < 4 ? a : 4 + 2 * (e - 3) + ((a >> (e - 2)) & 1)); }
  for (int a = 0; a < 16; a++) DCS[a] = ACS[a];
  for (int n = 0; n < 128; n++) { const int r = bitlen((u32)((2 * n + 4) >> 2)); RT[n] = (u8)(r > 7 ? 7 : r); }
#if defined(IMGPACK_NEON)
  for (int n = 0; n < 128; n++) for (int i = 0; i < 8; i++) RTV[n][i] = (i16)-(int)RT[n];
#endif
  for (int sy = 0; sy < 16; sy++) { for (int i = 0; i < 15; i++) TG[sy][i] = (i16)(i + 1 <= sy ? i + 1 : 32768 - 16 + i + 1); TG[sy][15] = 0; }
#if IMGPACK_RECIP
  RCP[0] = 0; RCP[1] = 0xFFFFFFFFu;
  for (u32 f = 2; f <= PTOT; f++) RCP[f] = (u32)(((u64)1 << 32) / f);
#endif
}

#ifndef IMGPACK_NO_THREADS
static pthread_once_t g_once = PTHREAD_ONCE_INIT;
static void ensure_tables(void) { pthread_once(&g_once, init_tables); }
#else
static int g_ready;
static void ensure_tables(void) { if (!g_ready) { init_tables(); g_ready = 1; } }
#endif

static u32 rd_u32(const u8 *p) { return (u32)p[0] | ((u32)p[1] << 8) | ((u32)p[2] << 16) | ((u32)p[3] << 24); }
static void wr_u32(u8 *p, u32 v) { p[0] = (u8)v; p[1] = (u8)(v >> 8); p[2] = (u8)(v >> 16); p[3] = (u8)(v >> 24); }
static u32 crc32(const u8 *p, size_t n)
{
  u32 c = 0xFFFFFFFFu;
  while (n >= 8) {
    const u32 a = rd_u32(p) ^ c, b = rd_u32(p + 4);
    c = CRCT[7][a & 255] ^ CRCT[6][(a >> 8) & 255] ^ CRCT[5][(a >> 16) & 255] ^ CRCT[4][a >> 24]
      ^ CRCT[3][b & 255] ^ CRCT[2][(b >> 8) & 255] ^ CRCT[1][(b >> 16) & 255] ^ CRCT[0][b >> 24];
    p += 8; n -= 8;
  }
  while (n--) c = CRCT[0][(c ^ *p++) & 255] ^ (c >> 8);
  return ~c;
}
/* ---------- byte buffer; a failed allocation sets .fail and later writes are dropped ---------- */
typedef struct { u8 *d; size_t n, cap; int fail; } Buf;
static int buf_grow(Buf *b, size_t add)
{
  if (b->fail) return 0;
  size_t nc = b->cap ? b->cap : 4096;
  while (nc < b->n + add) { if (nc > ((size_t)-1) / 2) { b->fail = 1; return 0; } nc *= 2; }
  u8 *p = (u8 *)realloc(b->d, nc);
  if (!p) { b->fail = 1; return 0; }
  b->d = p; b->cap = nc;
  return 1;
}
static inline void buf_put(Buf *b, u8 c) { if (b->n == b->cap && !buf_grow(b, 1)) return; b->d[b->n++] = c; }
static void buf_write(Buf *b, const u8 *p, size_t n) { if (!n || (b->n + n > b->cap && !buf_grow(b, n))) return; memcpy(b->d + b->n, p, n); b->n += n; }
static void buf_u32(Buf *b, u32 v) { buf_put(b, (u8)v); buf_put(b, (u8)(v >> 8)); buf_put(b, (u8)(v >> 16)); buf_put(b, (u8)(v >> 24)); }

/* ---------- JPEG structure ---------- */
typedef struct { int id, h, v, tq, td, ta, bw, bh; i16 *coef; u64 *mask; } Comp;   /* mask: per block, which coefficients are nonzero (bit = zigzag index) */
typedef struct {
  int W, H, nc, hmax, vmax, mcux, mcuy, ri;
  Comp c[4];
  u16 q[4][64]; i32 qr[4][64]; u8 haveq[4];       /* quantization steps and 2^24 / step */
  u8 hbits[2][4][17], hvals[2][4][256], haveh[2][4];
  size_t hdr_len;
} Jpg;

/* Parse SOI..SOS. Returns 1 only for files this codec can rebuild exactly:
   8-bit baseline or extended-sequential Huffman, one interleaved scan. */
static int jpg_parse(const u8 *d, size_t n, Jpg *j)
{
  memset(j, 0, sizeof *j);
  if (n < 4 || d[0] != 0xFF || d[1] != 0xD8) return 0;
  size_t p = 2; int sof = 0;
  for (;;) {
    if (p + 4 > n || d[p] != 0xFF) return 0;
    const int m = d[p + 1];
    const size_t L = ((size_t)d[p + 2] << 8) | d[p + 3];
    if (L < 2 || p + 2 + L > n) return 0;
    const u8 *s = d + p + 4; size_t sl = L - 2;
    if (m == 0xDB) {
      while (sl) {
        const int tq = s[0] & 15;
        if ((s[0] >> 4) != 0 || tq > 3 || sl < 65) return 0;
        for (int k = 0; k < 64; k++) { if (!s[1 + k]) return 0; j->q[tq][ZZ[k]] = s[1 + k]; j->qr[tq][ZZ[k]] = (1 << 24) / s[1 + k]; }
        j->haveq[tq] = 1; s += 65; sl -= 65;
      }
    } else if (m == 0xC4) {
      while (sl) {
        if (sl < 17) return 0;
        const int tc = s[0] >> 4, th = s[0] & 15; int cnt = 0;
        if (tc > 1 || th > 3) return 0;
        for (int i = 1; i <= 16; i++) cnt += s[i];
        if (cnt > 256 || sl < (size_t)(17 + cnt)) return 0;
        memcpy(j->hbits[tc][th], s, 17);
        memset(j->hvals[tc][th], 0, 256); memcpy(j->hvals[tc][th], s + 17, (size_t)cnt);
        j->haveh[tc][th] = 1; s += 17 + cnt; sl -= (size_t)(17 + cnt);
      }
    } else if (m == 0xC0 || m == 0xC1) {
      if (sof || sl < 6 || s[0] != 8) return 0;
      j->H = (s[1] << 8) | s[2]; j->W = (s[3] << 8) | s[4]; j->nc = s[5];
      if (!j->W || !j->H || j->nc < 1 || j->nc > 4 || sl != (size_t)(6 + 3 * j->nc)) return 0;
      for (int i = 0; i < j->nc; i++) {
        Comp *c = &j->c[i];
        c->id = s[6 + 3 * i]; c->h = s[7 + 3 * i] >> 4; c->v = s[7 + 3 * i] & 15; c->tq = s[8 + 3 * i];
        if (c->h < 1 || c->h > 4 || c->v < 1 || c->v > 4 || c->tq > 3) return 0;
      }
      sof = 1;
    } else if (m == 0xDD) {
      if (sl != 2) return 0;
      j->ri = (s[0] << 8) | s[1];
    } else if (m == 0xDA) {
      if (!sof || sl != (size_t)(4 + 2 * j->nc) || s[0] != j->nc) return 0;
      for (int i = 0; i < j->nc; i++) {
        Comp *c = &j->c[i];
        if (s[1 + 2 * i] != c->id) return 0;
        c->td = s[2 + 2 * i] >> 4; c->ta = s[2 + 2 * i] & 15;
        if (c->td > 3 || c->ta > 3 || !j->haveh[0][c->td] || !j->haveh[1][c->ta] || !j->haveq[c->tq]) return 0;
      }
      if (s[1 + 2 * j->nc] != 0 || s[2 + 2 * j->nc] != 63 || s[3 + 2 * j->nc] != 0) return 0;
      j->hdr_len = p + 2 + L;
      break;
    } else if ((m >= 0xC2 && m <= 0xCF) || (m >= 0xD0 && m <= 0xD9) || m == 0xDC || m == 0x01 || m == 0xFF || m == 0x00) {
      return 0;
    }
    p += 2 + L;
  }
  if (j->nc == 1) j->c[0].h = j->c[0].v = 1;
  for (int i = 0; i < j->nc; i++) { if (j->c[i].h > j->hmax) j->hmax = j->c[i].h; if (j->c[i].v > j->vmax) j->vmax = j->c[i].v; }
  j->mcux = (j->W + 8 * j->hmax - 1) / (8 * j->hmax);
  j->mcuy = (j->H + 8 * j->vmax - 1) / (8 * j->vmax);
  u64 tot = 0;
  for (int i = 0; i < j->nc; i++) { Comp *c = &j->c[i]; c->bw = j->mcux * c->h; c->bh = j->mcuy * c->v; tot += (u64)c->bw * (u64)c->bh; }
  return tot <= IMGPACK_MAX_BLOCKS;
}

static int jpg_alloc(Jpg *j)
{
  for (int i = 0; i < j->nc; i++) {
    const size_t nb = (size_t)j->c[i].bw * (size_t)j->c[i].bh;
    j->c[i].coef = (i16 *)calloc(nb * 64, sizeof(i16)); j->c[i].mask = (u64 *)calloc(nb, sizeof(u64));
    if (!j->c[i].coef || !j->c[i].mask) return 0;
  }
  return 1;
}
static void jpg_free(Jpg *j) { for (int i = 0; i < 4; i++) { free(j->c[i].coef); free(j->c[i].mask); j->c[i].coef = NULL; j->c[i].mask = NULL; } }

/* ---------- Huffman layer ---------- */
typedef struct { u16 fast[1 << HB]; i32 maxcode[17], valptr[17], mincode[17]; const u8 *vals; } HDec;
typedef struct { u32 e[256]; } HEnc;        /* per symbol: code << 8 | code length; 0 = the table has no such symbol */
typedef struct { size_t off; int nb, hi; } Hand;   /* where a band's bits start in the scan: byte offset, bits of that byte already used, their value */

static int hdec_build(const u8 *bits, const u8 *vals, HDec *h)
{
  memset(h, 0, sizeof *h);
  u32 code = 0; int k = 0;
  for (int len = 1; len <= 16; len++) {
    h->valptr[len] = k; h->mincode[len] = (i32)code;
    for (int i = 0; i < bits[len]; i++, k++) {
      if (code >= (1u << len)) return 0;
      if (len <= HB) {
        const u32 first = code << (HB - len), cnt = 1u << (HB - len);
        for (u32 x = 0; x < cnt; x++) h->fast[first + x] = (u16)((len << 8) | vals[k]);
      }
      code++;
    }
    h->maxcode[len] = bits[len] ? (i32)code - 1 : -1;
    code <<= 1;
  }
  h->vals = vals;
  return 1;
}

static void henc_build(const Jpg *j, HEnc *he)       /* he[class * 4 + id] */
{
  memset(he, 0, 8 * sizeof(HEnc));
  for (int tc = 0; tc < 2; tc++) for (int th = 0; th < 4; th++) if (j->haveh[tc][th]) {
    HEnc *h = &he[tc * 4 + th]; u32 cd = 0; int k = 0;
    for (int len = 1; len <= 16; len++) {
      for (int i = 0; i < j->hbits[tc][th][len]; i++, k++) { h->e[j->hvals[tc][th][k]] = (cd << 8) | (u32)len; cd++; }
      cd <<= 1;
    }
  }
}

typedef struct { const u8 *p, *end; u64 buf; int cnt; } BR;
static inline void br_fill(BR *b)
{
  while (b->cnt <= 56) {
    if (b->p >= b->end) return;
    const u8 c = *b->p;
    if (c == 0xFF) { if (b->p + 1 >= b->end || b->p[1] != 0) return; b->p += 2; }
    else b->p++;
    b->buf |= (u64)c << (56 - b->cnt);
    b->cnt += 8;
  }
}

#define HDECODE(h, sym) do { \
    const u32 e_ = (h)->fast[br.buf >> (64 - HB)]; \
    if (e_) { len = (int)(e_ >> 8); sym = (int)(e_ & 255); } \
    else { \
      for (len = HB + 1; ; len++) { \
        if (len > 16) goto done; \
        const i32 c_ = (i32)(br.buf >> (64 - len)); \
        if (c_ <= (h)->maxcode[len]) { \
          const i32 ix_ = (h)->valptr[len] + c_ - (h)->mincode[len]; \
          if (ix_ < 0 || ix_ > 255) goto done; \
          sym = (h)->vals[ix_]; break; \
        } \
      } \
    } \
    if (len > br.cnt) goto done; \
    br.buf <<= len; br.cnt -= len; \
  } while (0)

/* Huffman-decode the scan into c->coef. Fails on anything it could not re-create bit for bit.
   rows[k] is the first MCU row of band k; hand[k] receives where that band's bits start. */
static int scan_decode(const u8 *d, size_t n, Jpg *j, size_t *endpos, int *padval, int *rstpad, const int *rows, int nbands, Hand *hand)
{
  HDec *hd[2][4] = { { 0, 0, 0, 0 }, { 0, 0, 0, 0 } };
  int ok = 0, rp = -1, nk = 0;
  for (int i = 0; i < j->nc; i++) {
    const Comp *c = &j->c[i];
    for (int tc = 0; tc < 2; tc++) {
      const int th = tc ? c->ta : c->td;
      if (hd[tc][th]) continue;
      hd[tc][th] = (HDec *)malloc(sizeof(HDec));
      if (!hd[tc][th] || !hdec_build(j->hbits[tc][th], j->hvals[tc][th], hd[tc][th])) goto done;
    }
  }
  {
    const u8 *scan0 = d + j->hdr_len;
    BR br; br.p = scan0; br.end = d + n; br.buf = 0; br.cnt = 0;
    int pred[4] = { 0, 0, 0, 0 }, rst = 0, len;
    const long total = (long)j->mcux * j->mcuy;
    for (long m = 0; m < total; m++) {
      const int my = (int)(m / j->mcux), mx = (int)(m % j->mcux);
      if (!mx && nk < nbands && my == rows[nk]) {           /* a band starts here: note where its bits begin */
        const u8 *p2 = br.p;
        for (int i = (br.cnt + 7) >> 3; i > 0; i--) { p2--; if (p2 > scan0 && p2[0] == 0 && p2[-1] == 0xFF) p2--; }   /* step back over buffered bytes; FF 00 is one byte */
        hand[nk].off = (size_t)(p2 - scan0); hand[nk].nb = (8 - (br.cnt & 7)) & 7;
        hand[nk].hi = hand[nk].nb ? *p2 >> (8 - hand[nk].nb) : 0;
        nk++;
      }
      if (j->ri && m && m % j->ri == 0) {
        br_fill(&br);
        if (br.cnt >= 8) goto done;
        if (br.cnt) {                                   /* padding before a restart marker: all ones or all zeros, consistently */
          const u32 pv = (u32)(br.buf >> (64 - br.cnt));
          const int bit = pv == (1u << br.cnt) - 1 ? 1 : (pv == 0 ? 0 : -1);
          if (bit < 0 || (rp >= 0 && rp != bit)) goto done;
          rp = bit;
        }
        br.buf = 0; br.cnt = 0;
        if (br.end - br.p < 2 || br.p[0] != 0xFF || br.p[1] != 0xD0 + rst) goto done;
        br.p += 2; rst = (rst + 1) & 7; pred[0] = pred[1] = pred[2] = pred[3] = 0;
      }
      for (int ci = 0; ci < j->nc; ci++) {
        Comp *c = &j->c[ci];
        const HDec *hdc = hd[0][c->td], *hac = hd[1][c->ta];
        for (int by = 0; by < c->v; by++) for (int bx = 0; bx < c->h; bx++) {
          const size_t bi = (size_t)(my * c->v + by) * c->bw + (size_t)(mx * c->h + bx);
          i16 *blk = c->coef + bi * 64;
          int s; u64 zm = 0;
          if (br.cnt < 32) br_fill(&br);
          HDECODE(hdc, s);
          if (s > 11) goto done;
          int diff = 0;
          if (s) {
            if (s > br.cnt) goto done;
            const int v = (int)(br.buf >> (64 - s)); br.buf <<= s; br.cnt -= s;
            diff = v < (1 << (s - 1)) ? v - (1 << s) + 1 : v;
          }
          pred[ci] += diff;
          if (pred[ci] < -2047 || pred[ci] > 2047) goto done;
          blk[0] = (i16)pred[ci];
          for (int k = 1; k < 64;) {
            int rs;
            if (br.cnt < 32) br_fill(&br);
            HDECODE(hac, rs);
            const int r = rs >> 4; s = rs & 15;
            if (!s) { if (r == 15) { k += 16; continue; } if (r == 0) break; goto done; }
            k += r;
            if (k > 63 || s > 10 || s > br.cnt) goto done;
            const int v = (int)(br.buf >> (64 - s)); br.buf <<= s; br.cnt -= s;
            blk[ZZ[k]] = (i16)(v < (1 << (s - 1)) ? v - (1 << s) + 1 : v);
            zm |= (u64)1 << k; k++;
          }
          c->mask[bi] = zm;
        }
      }
    }
    if (nk != nbands) goto done;
    br_fill(&br);
    if (br.cnt >= 8) goto done;
    *padval = br.cnt ? (int)(br.buf >> (64 - br.cnt)) : 0;
    if (br.end - br.p < 2 || br.p[0] != 0xFF || br.p[1] != 0xD9) goto done;
    *endpos = (size_t)(br.p - d) + 2;
    *rstpad = rp < 0 ? 1 : rp;
    ok = 1;
  }
done:
  for (int a = 0; a < 2; a++) for (int b = 0; b < 4; b++) free(hd[a][b]);
  return ok;
}

/* Append lv bits. Whole bytes leave the 64-bit accumulator four at a time; a byte of FF is followed by a zero byte, as JPEG requires. */
#define PUT(cv, lv) do { \
    acc = (acc << (lv)) | (u64)(cv); nb += (int)(lv); \
    if (nb >= 32) { \
      const u32 w_ = (u32)(acc >> (nb - 32)); \
      if (!(((w_ & 0x7F7F7F7Fu) + 0x01010101u) & w_ & 0x80808080u)) { op[0] = (u8)(w_ >> 24); op[1] = (u8)(w_ >> 16); op[2] = (u8)(w_ >> 8); op[3] = (u8)w_; op += 4; } \
      else for (int i_ = 24; i_ >= 0; i_ -= 8) { const u8 b_ = (u8)(w_ >> i_); *op++ = b_; if (b_ == 0xFF) *op++ = 0; } \
      nb -= 32; \
    } } while (0)
#define FLUSH_BYTES() do { while (nb >= 8) { const u8 b_ = (u8)(acc >> (nb - 8)); *op++ = b_; if (b_ == 0xFF) *op++ = 0; nb -= 8; } } while (0)

/* Huffman-encode MCUs m0..m1-1 back into scan bytes, appended to o. The range starts inside a byte:
   nb bits of it are already used and hold the value hi. Bits left over at the end belong to the
   next range and are dropped, unless this is the last range, which is padded and closed with EOI. */
static int scan_encode_range(const Jpg *j, const HEnc *he, long m0, long m1, int nb, int hi, int is_last, int padval, int rstpad, Buf *o)
{
  u64 acc = (u64)hi; int pred[4] = { 0, 0, 0, 0 }, rst = 0, mcublocks = 0;
  if (m0 > 0) {
    if (j->ri) rst = (int)(((m0 - 1) / j->ri) & 7);
    if (!(j->ri && m0 % j->ri == 0)) {                  /* DC predictors: the last block of each component in the MCU before */
      const int my = (int)((m0 - 1) / j->mcux), mx = (int)((m0 - 1) % j->mcux);
      for (int ci = 0; ci < j->nc; ci++) {
        const Comp *c = &j->c[ci];
        pred[ci] = c->coef[((size_t)(my * c->v + c->v - 1) * c->bw + (size_t)(mx * c->h + c->h - 1)) * 64];
      }
    }
  }
  for (int ci = 0; ci < j->nc; ci++) mcublocks += j->c[ci].h * j->c[ci].v;
  const size_t need = (size_t)mcublocks * 440 + 32;      /* more than one MCU can ever take, byte stuffing included */
  for (long m = m0; m < m1; m++) {
    if (o->cap - o->n < need && !buf_grow(o, need)) return 0;
    u8 *op = o->d + o->n;
    if (j->ri && m && m % j->ri == 0) {
      FLUSH_BYTES();
      if (nb) { const int k = 8 - nb; acc = (acc << k) | (rstpad ? (1u << k) - 1 : 0u); nb = 8; FLUSH_BYTES(); }
      *op++ = 0xFF; *op++ = (u8)(0xD0 + rst);
      rst = (rst + 1) & 7; pred[0] = pred[1] = pred[2] = pred[3] = 0;
    }
    const int my = (int)(m / j->mcux), mx = (int)(m % j->mcux);
    for (int ci = 0; ci < j->nc; ci++) {
      const Comp *c = &j->c[ci];
      const HEnc *hdc = &he[c->td], *hac = &he[4 + c->ta];
      const u32 zrl = hac->e[0xF0], eob = hac->e[0];
      for (int by = 0; by < c->v; by++) for (int bx = 0; bx < c->h; bx++) {
        const size_t bi = (size_t)(my * c->v + by) * c->bw + (size_t)(mx * c->h + bx);
        const i16 *blk = c->coef + bi * 64;
        const int diff = blk[0] - pred[ci]; pred[ci] = blk[0];
        int s = bitlen((u32)iabs(diff));
        if (s > 11) return 0;
        const u32 ed = hdc->e[s];
        if (!(ed & 255)) return 0;
        PUT(((u64)(ed >> 8) << s) | ((u32)(diff < 0 ? diff - 1 : diff) & ((1u << s) - 1)), (ed & 255) + (u32)s);
        u64 mk = c->mask[bi] & ~(u64)1;                 /* the nonzero AC coefficients, by zigzag index */
        int prev = 0;
        while (mk) {
          const int k = ctz64(mk);
          mk &= mk - 1;
          int run = k - prev - 1; prev = k;
          while (run > 15) { if (!(zrl & 255)) return 0; PUT(zrl >> 8, zrl & 255); run -= 16; }
          const int v = blk[ZZ[k]];
          s = bitlen((u32)iabs(v));
          if (!s || s > 10) return 0;
          const u32 ea = hac->e[(run << 4) | s];
          if (!(ea & 255)) return 0;
          PUT(((u64)(ea >> 8) << s) | ((u32)(v < 0 ? v - 1 : v) & ((1u << s) - 1)), (ea & 255) + (u32)s);
        }
        if (prev < 63) { if (!(eob & 255)) return 0; PUT(eob >> 8, eob & 255); }
      }
    }
    o->n = (size_t)(op - o->d);
  }
  {
    if (o->cap - o->n < 32 && !buf_grow(o, 32)) return 0;
    u8 *op = o->d + o->n;
    FLUSH_BYTES();
    if (is_last) {
      if (nb) { const int k = 8 - nb; acc = (acc << k) | ((u32)padval & ((1u << k) - 1)); nb = 8; FLUSH_BYTES(); }
      *op++ = 0xFF; *op++ = 0xD9;
    }
    o->n = (size_t)(op - o->d);
  }
  return 1;
}

/* ---------- arithmetic coder ---------- */
typedef struct {
  int enc, bad;
  u32 x1, x2, x;
  Buf out; const u8 *in; size_t ip, il;
  u32 *tab; i32 *mw, *mw2, *mf; u16 *apm, *apm2; /* max level: NI context tables one after another, mixers, two correction maps */
  Cdf *cd; u32 *bs;                             /* fast level: symbol tables, single-bit slots */
  u32 *rec; size_t nrec; u32 nblk;              /* fast level, packing: buffered symbols of the open chunk, its block count */
  u32 xa, xa2, xb, par, nleft; const u8 *dp, *dend, *dsafe; int tailmode, started; u8 tail[2 * TAILB];   /* fast level, unpacking: states, blocks left in the chunk, read position */
#ifdef IMGPACK_STATS
  double cost[NCAT]; unsigned cnt[NCAT];
#endif
} Coder;

/* Code one bit whose chance of being 1 is p/4096. Packing writes it, unpacking reads it. */
static inline int arith(Coder *z, int y, int p)
{
  const u32 xmid = z->x1 + (u32)(((u64)(z->x2 - z->x1) * (u32)p) >> 12);
  if (!z->enc) y = z->x <= xmid;
  if (y) z->x2 = xmid; else z->x1 = xmid + 1;
  while (((z->x1 ^ z->x2) & 0xFF000000u) == 0) {
    if (z->enc) buf_put(&z->out, (u8)(z->x2 >> 24));
    else z->x = (z->x << 8) | (z->ip < z->il ? z->in[z->ip++] : 0);
    z->x1 <<= 8; z->x2 = (z->x2 << 8) | 255;
  }
  return y;
}

/* ---------- max level: many hashed estimates per bit ---------- */
/* Code one binary decision. h[] are n context hashes; each owns an adaptive probability.
   Their predictions are mixed with weights chosen by sel and sel2, then refined by an APM. */
static inline int code(Coder *z, int y, const u32 *h, int n, int sel, int sel2, int actx, int cat)
{
  u32 *sl[NI]; int st[NI];
  i32 *w = z->mw + sel * NI, *w2 = z->mw2 + sel2 * NI, *wf = z->mf + cat * 2;
  i64 dot = 0, dot2 = 0;
#ifdef DEBUG
  if (sel < 0 || sel >= NSEL || sel2 < 0 || sel2 >= NSEL2 || actx < 0 || actx >= NAPM || n > NI) abort();
#endif
  for (int i = 0; i < n; i++) {
    u32 *s = z->tab + ((size_t)i << TBITS) + ((h[i] * 0x9E3779B1u) >> (32 - TBITS));
    sl[i] = s; st[i] = STRETCH[*s >> 20]; dot += (i64)w[i] * st[i]; dot2 += (i64)w2[i] * st[i];
  }
  int d1 = (int)(dot >> 16), d2 = (int)(dot2 >> 16);
  if (d1 > 2047) d1 = 2047; else if (d1 < -2047) d1 = -2047;
  if (d2 > 2047) d2 = 2047; else if (d2 < -2047) d2 = -2047;
#if MIX2
  int d = (int)(((i64)wf[0] * d1 + (i64)wf[1] * d2) >> 16);
#else
  int d = d1;
#endif
  if (d > 2047) d = 2047; else if (d < -2047) d = -2047;
  const int pm = SQUASH(d);
  u16 *at = z->apm + actx * 33 + ((d + 2048) >> 7);
  const int wt = (d + 2048) & 127;
  const int pa = (at[0] * (128 - wt) + at[1] * wt) >> 11;
  u16 *at2 = z->apm2 + ((h[0] * 0x9E3779B1u) >> 20) * 33 + ((d + 2048) >> 7);      /* second map, chosen by the first context */
  const int pa2 = (at2[0] * (128 - wt) + at2[1] * wt) >> 11;
  int p = (2 * pm + 3 * pa + 3 * pa2 + 4) >> 3;
  if (p < 1) p = 1; else if (p > 4095) p = 4095;
  const u32 xmid = z->x1 + (u32)(((u64)(z->x2 - z->x1) * (u32)p) >> 12);
  if (!z->enc) y = z->x <= xmid;
  if (y) z->x2 = xmid; else z->x1 = xmid + 1;
  while (((z->x1 ^ z->x2) & 0xFF000000u) == 0) {
    if (z->enc) buf_put(&z->out, (u8)(z->x2 >> 24));
    else z->x = (z->x << 8) | (z->ip < z->il ? z->in[z->ip++] : 0);
    z->x1 <<= 8; z->x2 = (z->x2 << 8) | 255;
  }
  const int err = ((y << 12) - SQUASH(d1)) * MIXLR, err2 = ((y << 12) - SQUASH(d2)) * MIXLR, ef = ((y << 12) - pm) * FLR;
  wf[0] += (d1 * ef + 0x8000) >> 16; wf[1] += (d2 * ef + 0x8000) >> 16;
  for (int i = 0; i < n; i++) {
    w[i] += (st[i] * err + 0x8000) >> 16; w2[i] += (st[i] * err2 + 0x8000) >> 16;
    const u32 v = *sl[i]; const int c = (int)(v & 1023); i32 pr = (i32)(v >> 10);
    pr += (i32)(((i64)((y ? 4194303 : 0) - pr) * RECIP[c]) >> 16);
    *sl[i] = ((u32)pr << 10) | (u32)(c < LIMIT ? c + 1 : c);
  }
  { const int g = (y << 16) + (y << APMRATE) - y - y; u16 *a = at + (wt >> 6), *a2 = at2 + (wt >> 6); *a = (u16)(*a + ((g - *a) >> APMRATE)); *a2 = (u16)(*a2 + ((g - *a2) >> APMRATE)); }
#ifdef IMGPACK_STATS
  z->cost[cat] -= log2((y ? p : 4096 - p) / 4096.0); z->cnt[cat]++;
#endif
  return y;
}

/* Code a magnitude: zero flag, bit length in unary, then the bits below the leading one. */
static int code_mag(Coder *z, int a, int forced, const u32 *hb, int nh, int sel, int sel2, int apm, int kind, int mctx, int apr, int pos)
{
  u32 h[NI];
  if (!forced) {
    for (int i = 0; i < nh; i++) h[i] = hb[i] * 16u;
    if (!code(z, a != 0, h, nh, sel, sel2, apm, CAT_IZ + kind * 4)) return 0;
  }
  int ea = 0;
  if (z->enc) for (int t = a; t; t >>= 1) ea++;
  int e = 1;
  for (; e < 14; e++) {
    const int s = e < 3 ? e : 3;
    for (int i = 0; i < nh; i++) h[i] = hb[i] * 16u + (u32)e;
    if (!code(z, ea > e, h, nh, sel + s, sel2 + s, apm + s, CAT_IE + kind * 4)) break;
  }
  int mv = 1;
  for (int bp = e - 2; bp >= 0; bp--) {
    int pre = mv;
    while (pre >= 8) pre >>= 1;
    h[0] = H4(90 + kind, e * 16 + bp, pre, mctx, 0);
    h[1] = H4(93 + kind, e * 16 + bp, pre, 0, 0);
    int nm = 2;
    if (MPRED && apr >= 0) {
      int dq = ((apr - (mv << (bp + 1)) - (1 << bp)) * 4) >> bp;      /* where the prediction sits relative to this bit's threshold */
      dq = dq > 8 ? 8 : (dq < -8 ? -8 : dq);
      h[nm++] = H4(96, kind, imin(bp, 5), dq + 8, imin(e, 6));
    }
    h[nm++] = H4(97 + kind, pos, e * 16 + bp, pre, 0);        /* the same bit at the same position in the block */
    mv = mv * 2 + code(z, (a >> bp) & 1, h, nm, SEL_M + kind * 16 + e, SEL2_M + kind * 8 + imin(bp, 7), APM_M + kind * 16 + e, CAT_IM + kind * 4);
  }
  return mv;
}

/* ---------- coefficient model: shared state ---------- */
typedef struct {                    /* one image */
  const Jpg *j;
  u8 *nz7[4], *nzr[4], *nzc[4];     /* nonzero counts per block: inner 7x7, top row, left column */
  int lumaok[4], cbok;
  int level, nb, pad, rstpad;       /* number of bands; padding bits of the scan */
  const HEnc *he; const Hand *hand; /* Huffman code tables; packing: where each band's scan bits start */
  const u8 *scan; size_t scan_len;  /* packing: the original scan, to check against */
} Model;
typedef struct {                    /* per band and component: side data for two block rows */
  i16 *dres;                        /* per block: how far off the DC prediction was */
  i32 *g;                           /* per block: 1-D DCTs of the bottom pixel row and right pixel column (fast: 2 x 8, max: 4 x 8) */
  u8 *eres;                         /* max level, per block: 2 x 8 edge prediction errors */
} Roll;
enum { BAND_NEW, BAND_OK, BAND_NOMEM, BAND_BAD };
typedef struct {
  Model *m; Coder z; Roll r[4];
  int k, enc, r0, r1, state;        /* band number; MCU rows r0..r1-1 */
  const u8 *in; size_t il;          /* unpacking: this band's coded bytes */
  int hnb, hhi; Buf hbuf;           /* unpacking: where its scan bits start, and its rebuilt scan bytes */
} Band;

/* Code one block. y0 is the first block row of this band: rows above it are never looked at,
   so bands are independent and can run on different threads. */
static void code_block_max(Band *bd, int c, int bx, int by, int y0)
{
  Coder *z = &bd->z; Model *m = bd->m; Roll *rl = &bd->r[c];
  const Jpg *j = m->j; const Comp *cp = &j->c[c];
  const int bw = cp->bw, ci = c > 2 ? 0 : c, up = by > y0;
  const size_t b = (size_t)by * (size_t)bw + (size_t)bx;
  const size_t cu = (size_t)(by & 1) * (size_t)bw + (size_t)bx, ab = (size_t)((by & 1) ^ 1) * (size_t)bw + (size_t)bx;   /* this block / the one above, in the two-row buffers */
  i16 *T = cp->coef + b * 64;                     /* this block in the image: read when packing, filled when unpacking */
  i16 R[64];                                      /* what both sides know of this block so far */
  memset(R, 0, sizeof R);
  memset(rl->eres + cu * 16, 0, 16);
  const i16 *S = z->enc ? T : NULL;
  const i16 *A = up ? T - (size_t)bw * 64 : ZB, *L = bx ? T - 64 : ZB;
  const i16 *AL = (bx && up) ? A - 64 : ZB, *AR = (up && bx + 1 < bw) ? A + 64 : ZB;
  const u16 *q = j->q[cp->tq];
  const i16 *Y[4]; size_t yb[4]; int ny = 0;
  const i16 *CB = ZB; int cbnz = 0, cbr = 0, cbc = 0;
  u32 h[NI], hb[NI], hs[4];
  u64 zm = 0;

  if (c && m->lumaok[c]) {
    const Comp *c0 = &j->c[0]; const int hy = c0->h / cp->h, vy = c0->v / cp->v;
    for (int jj = 0; jj < vy; jj++) for (int ii = 0; ii < hy; ii++) {
      yb[ny] = (size_t)(by * vy + jj) * (size_t)c0->bw + (size_t)(bx * hy + ii);
      Y[ny] = c0->coef + yb[ny] * 64; ny++;
    }
  }
  if (c == 2 && m->cbok) { CB = j->c[1].coef + b * 64; cbnz = m->nz7[1][b]; cbr = m->nzr[1][b]; cbc = m->nzc[1][b]; }

  /* ---- how many of the 49 inner coefficients are nonzero ---- */
  const int nA = up ? m->nz7[c][b - bw] : 50, nL = bx ? m->nz7[c][b - 1] : 50;
  const int nAL = (bx && up) ? m->nz7[c][b - bw - 1] : 50, nAR = (up && bx + 1 < bw) ? m->nz7[c][b - bw + 1] : 50;
  const int navg = (up && bx) ? (nA + nL + 1) / 2 : (up ? nA : (bx ? nL : 50));
  int ynz = 0;
  for (int i = 0; i < ny; i++) ynz += m->nz7[0][yb[i]];
  int nz7 = 0;
  if (z->enc) for (int i = 0; i < 49; i++) nz7 += S[INT7[i]] != 0;
  {
    int node = 1;
    for (int k = 5; k >= 0; k--) {
      int n = 0;
      h[n++] = H4(1, ci, node, navg, 0);
      h[n++] = H4(2, ci, node, nA, lgq(nL));
      h[n++] = H4(3, ci, node, nL, lgq(nA));
      h[n++] = H4(4, ci, node, lgq(nAL), lgq(nAR));
      h[n++] = c ? H4(5, ci, node, ny ? lgq(ynz) + 1 : 0, cbnz)
                 : H4(6, node, bx > 1 ? m->nz7[c][b - 2] : 50, by > y0 + 1 ? lgq(m->nz7[c][b - 2 * (size_t)bw]) : 20, 0);
      h[n++] = H4(7, ci, node, 0, 0);
      node = node * 2 + code(z, (nz7 >> k) & 1, h, n, SEL_NZ7 + ci * 6 + (5 - k), SEL2_NZ7 + ci * 64 + node, APM_NZ7 + ci * 64 + node, CAT_NZ7);
    }
    nz7 = node - 64;
    if (nz7 > 49) { nz7 = 49; z->bad = 1; }
  }
  m->nz7[c][b] = (u8)nz7;

  /* ---- the 49 inner coefficients, zigzag order ---- */
  {
    int left = nz7, sum = 0, p1 = 0, p2 = 0;
    for (int i = 0; i < 49 && left > 0; i++) {
      const int n = INT7[i], v = n >> 3, u = n & 7, posleft = 49 - i;
      const int a = iabs(A[n]), l = iabs(L[n]);
      int ws = lgq(2 * a + 2 * l + iabs(AL[n]) + iabs(AR[n]));
      if (ws > 11) ws = 11;
      const int f1 = v > 1 ? iabs(R[n - 8]) : 0, f2 = u > 1 ? iabs(R[n - 1]) : 0, f3 = (v > 1 && u > 1) ? iabs(R[n - 9]) : 0;
      int yl = 0;
      for (int k = 0; k < ny; k++) yl += iabs(Y[k][n]);
      const int cb = iabs(CB[n]), lfb = lgq(left);
      int nh = 0;
      hb[nh++] = H4(10, ci, n, lfb, ws);
      hb[nh++] = H4(11, ci, left, posleft, 0);
      hb[nh++] = H4(12, ci, n, imin(a, 7), imin(l, 7));
      hb[nh++] = H4(13, ci, n, imin(f1, 3) * 16 + imin(f2, 3) * 4 + imin(f3, 3), p1 * 4 + p2);
      hb[nh++] = c ? H4(14, ci, n, lgq(yl), imin(cb, 3)) : H4(15, n, imin(iabs(AL[n]), 3), imin(iabs(AR[n]), 3), lgq(nz7));
      hb[nh++] = H4(16, ci, n, lgq(nz7), lgq(sum));
      hb[nh++] = H4(17, ci, n, 0, 0);
      hb[nh++] = H4(18, ci, u + v, ws, lfb);
      if (IADJ) {
        const int na = iabs(A[n - 1]) + iabs(L[n - 1]) + iabs(A[n - 8]) + iabs(L[n - 8])
                     + (u < 7 ? iabs(A[n + 1]) + iabs(L[n + 1]) : 0) + (v < 7 ? iabs(A[n + 8]) + iabs(L[n + 8]) : 0);
        hb[nh++] = H4(20, ci, n, imin(lgq(na), 12), ws);
      }
      if (ICX) hb[nh++] = H4(19, ci, n, imin(lgq(2 * a + 2 * l + iabs(AL[n]) + iabs(AR[n]) + 2 * f1 + 2 * f2 + f3), 13), lfb);
      const int av = code_mag(z, z->enc ? iabs(S[n]) : 0, left == posleft, hb, nh,
                              SEL_I + (ci * 13 + lfb) * 4, SEL2_I + (ci * 64 + n) * 4, APM_I + (ci * 64 + n) * 4, 0, ci * 12 + ws, -1, ci * 64 + n);
      int val = 0;
      if (av) {
        const int neg = arith(z, z->enc ? S[n] < 0 : 0, 2048);        /* inner signs are unpredictable: stored as they are */
#ifdef IMGPACK_STATS
        z->cost[CAT_IS] += 1; z->cnt[CAT_IS]++;
#endif
        val = neg ? -av : av; left--;
        zm |= (u64)1 << ZINV[n];
      }
      R[n] = (i16)val;
      sum += av; p2 = p1; p1 = imin(av, 3);
    }
  }

  /* ---- top row and left column: predicted from the neighbour's touching pixel row ---- */
  i32 D[64];
  for (int n = 0; n < 64; n++) D[n] = clamp15((i64)R[n] * q[n]);
  for (int kind = 0; kind < 2; kind++) {
    u8 *nzE = kind ? m->nzc[c] : m->nzr[c];
    const int step = kind ? 8 : 1, perp = kind ? 1 : 8, ki = kind * 3 + ci;
    const int have = kind ? bx > 0 : up;
    const i32 *gn = have ? (kind ? rl->g + (cu - 1) * 32 : rl->g + ab * 32) : NULL;        /* neighbour: [0..7] bottom row, [8..15] right column, then the two extrapolated ones */
    const i32 *G = gn ? gn + (kind ? 8 : 0) : NULL, *G2 = gn ? gn + (kind ? 24 : 16) : NULL;
    int prs[8], prg[8], npr = 0, spr = 0;
    for (int t = 1; t <= 7; t++) {
      prs[t] = prg[t] = 0;
      if (have) {
        const int n = t * step; i64 s1 = G[t], s2 = G2[t];
        for (int k = 1; k <= 7; k++) { const i32 dv = D[n + k * perp]; s1 -= (i64)MK[k] * dv; s2 -= (i64)MG[k] * dv; }
        s1 = rdiv(s1, (i64)1024 * q[n]); s2 = rdiv(s2, (i64)1024 * q[n]);
        prs[t] = s1 > 1023 ? 1023 : (s1 < -1023 ? -1023 : (int)s1);
        prg[t] = s2 > 1023 ? 1023 : (s2 < -1023 ? -1023 : (int)s2);
        npr += prs[t] != 0; spr += iabs(prs[t]);
      }
    }
    int cnt = 0, adj = 0;
    if (z->enc) for (int t = 1; t <= 7; t++) cnt += S[t * step] != 0;
    for (int t = 1; t <= 7; t++) adj += R[t * step + perp] != 0;
    const int eA = up ? nzE[b - bw] : 8, eL = bx ? nzE[b - 1] : 8;
    int ye = 0;
    for (int k = 0; k < ny; k++) ye += (kind ? m->nzc[0] : m->nzr[0])[yb[k]];
    const int cbe = kind ? cbc : cbr, nzb = imin(lgq(nz7), 6);
    {
      int node = 1;
      for (int k = 2; k >= 0; k--) {
        int n = 0;
        h[n++] = H4(30, ki, node, lgq(nz7), adj);
        h[n++] = H4(31, ki, node, eA, eL);
        h[n++] = H4(32, ki, node, adj, kind ? m->nzr[c][b] : 9);
        h[n++] = H4(33, ki, node, c ? (ny ? lgq(ye) + 1 : 0) * 8 + cbe : (kind ? eL : eA), nzb);
        h[n++] = H4(34, ki, node, 0, 0);
        if (ECP) {
          h[n++] = H4(35, ki, node, have ? npr : 8, imin(adj, 3));
          h[n++] = H4(36, ki, node, have ? imin(lgq(spr), 9) : 10, nzb);
        }
        node = node * 2 + code(z, (cnt >> k) & 1, h, n, SEL_NZE + ki * 3 + (2 - k), SEL2_NZE + ki * 8 + node, APM_NZE + ki * 8 + node, CAT_NZE);
      }
      cnt = node - 8;
    }
    const u8 *erA = up ? rl->eres + ab * 16 + kind * 8 : NULL, *erL = bx ? rl->eres + (cu - 1) * 16 + kind * 8 : NULL;
    u8 *erC = rl->eres + cu * 16 + kind * 8;
    int ersum = 0;
    for (int t = 1; t <= 7; t++) ersum += (erA ? erA[t] : 0) + (erL ? erL[t] : 0);
    const int ersb = (erA || erL) ? 1 + imin(lgq(ersum), 12) : 0;
    int left = cnt, e1 = 0, e2 = 0;
    for (int t = 1; t <= 7 && left > 0; t++) {
      const int n = t * step, pr = prs[t], pg = prg[t];
      const int lf = left;
      const int apr = iabs(pr), apg = iabs(pg), pb = have ? 1 + imin(lgq(apr), 9) : 0;
      const int a = iabs(A[n]), l = iabs(L[n]);
      int ws = lgq(2 * a + 2 * l + iabs(AL[n]) + iabs(AR[n]));
      if (ws > 11) ws = 11;
      const int c1 = iabs(R[n + perp]), c2 = iabs(R[n + 2 * perp]);
      int yl = 0;
      for (int k = 0; k < ny; k++) yl += iabs(Y[k][n]);
      const int cb = iabs(CB[n]);
      int nh = 0;
      hb[nh++] = H4(40, ki, t, lf, pb);
      hb[nh++] = H4(41, ki, t, have ? imin(apr, 15) : 16, ws);
      hb[nh++] = H4(42, ki, t, imin(a, 7), imin(l, 7));
      hb[nh++] = H4(43, ki, t, imin(c1, 3) * 4 + imin(c2, 3), e1 * 4 + e2);
      hb[nh++] = H4(44, ki, t, lgq(nz7), lf);
      hb[nh++] = c ? H4(45, ki, t, lgq(yl), imin(cb, 3)) : H4(46, ki, t, pb, imin(c1, 3) * 8 + lf);
      hb[nh++] = H4(47, ki, t, 0, 0);
      if (EERR) {
        hb[nh++] = H4(55, ki, t, (erA || erL) ? 1 + imin(lgq((erA ? erA[t] : 0) + (erL ? erL[t] : 0)), 9) : 0, pb);
        hb[nh++] = H4(56, ki, t, ersb, lf);
      }
      if (GRAD) {
        hb[nh++] = H4(48, ki, t, have ? imin(apg, 15) * 2 + ((pr < 0) == (pg < 0)) : 40, have ? imin(apr, 15) : 16);
        hb[nh++] = H4(49, ki, t, have ? imin(lgq(iabs(pr + pg)), 12) : 13, lf);
      }
      const int av = code_mag(z, z->enc ? iabs(S[n]) : 0, left == 8 - t, hb, nh,
                              SEL_E + (ki * 8 + lf) * 4, SEL2_E + (ki * 11 + pb) * 4, APM_E + (ki * 8 + t) * 4, 1, ki * 12 + pb, have ? apr : -1, ki * 8 + t);
      int val = 0;
      if (av) {
        const int ref = pr ? pr < 0 : pg < 0, am = imin(av, 3);
        int ns = 0;
        hs[ns++] = H4(50, ki, t, imin(apr, 7), am);
        hs[ns++] = H4(51, ki, t, rel3(A[n], ref) * 3 + rel3(L[n], ref), have ? (apr ? 2 : 1) : 0);
        hs[ns++] = H4(52, ki, imin(apr, 15), imin(av, 7), rel3(CB[n], ref));
        if (GRAD) hs[ns++] = H4(53, ki, t, rel3(pg, ref) * 8 + imin(apg, 7), am * 8 + imin(apr, 7));
        const int neg = code(z, z->enc ? (S[n] < 0) ^ ref : 0, hs, ns, SEL_S + 3 + ki, SEL2_S + 192 + ki * 8 + imin(apr, 7), APM_S + 9 + ki * 8 + imin(apr, 7), CAT_ES) ^ ref;
        val = neg ? -av : av; left--;
        zm |= (u64)1 << ZINV[n];
      }
      R[n] = (i16)val; D[n] = clamp15((i64)val * q[n]);
      erC[t] = (u8)imin(iabs(val - pr), 255);
      e2 = e1; e1 = imin(av, 3);
    }
    nzE[b] = (u8)cnt;
  }

  /* 1-D DCT of this block's bottom pixel row and right pixel column, for the blocks below and to the right */
  {
    i32 *gb = rl->g + cu * 32, *gr = gb + 8, *gbg = gb + 16, *grg = gb + 24;
    for (int t = 1; t < 8; t++) {
      i64 s1 = 0, s2 = 0, s3 = 0, s4 = 0;
      for (int k = 0; k < 8; k++) {
        const i64 mk = (k & 1) ? -(i64)MK[k] : (i64)MK[k], mg = (k & 1) ? -(i64)MG[k] : (i64)MG[k];
        s1 += mk * D[k * 8 + t]; s2 += mk * D[t * 8 + k];
        s3 += mg * D[k * 8 + t]; s4 += mg * D[t * 8 + k];
      }
      gb[t] = (i32)s1; gr[t] = (i32)s2; gbg[t] = (i32)s3; grg[t] = (i32)s4;
    }
  }

  /* ---- DC: predicted so the block's border rows match the neighbours' on average ---- */
  int P = 0, spread = 0, tl = 0, ne = 0;
  {
    i64 pt = 0, pl = 0;
    if (up) { const i32 *gn = rl->g + ab * 32; pt = ((i64)gn[0] + gn[16]) / 2; for (int k = 1; k < 8; k++) pt -= (i64)WD[k] * D[k * 8]; pt = rdiv(pt, (i64)1024 * q[0]); ne += 8; }
    if (bx) { const i32 *gn = rl->g + (cu - 1) * 32; pl = ((i64)gn[8] + gn[24]) / 2; for (int k = 1; k < 8; k++) pl -= (i64)WD[k] * D[k]; pl = rdiv(pl, (i64)1024 * q[0]); ne += 8; }
    if (up && bx) { tl = (int)(pt - pl); spread = iabs(tl); P = (int)((pt + pl + 1) >> 1); } else P = (int)(pt + pl);
  }
  if (P > 2047) P = 2047; else if (P < -2047) P = -2047;
  {
    const int dA = up ? A[0] : 0, dL = bx ? L[0] : 0;
    const int rA = up ? rl->dres[ab] : 0, rL = bx ? rl->dres[cu - 1] : 0;
    const int nzt = nz7 + m->nzr[c][b] + m->nzc[c][b];
    const int sp = imin(lgq(spread), 15);
    const int tlb = (tl < 0 ? -1 : 1) * imin(lgq(iabs(tl)), 7) + 8;
    const int nbd = ne ? ((up && bx) ? (dA + dL) / 2 : (up ? dA : dL)) - P : 0;
    const int nbb = (nbd < 0 ? -1 : 1) * imin(lgq(iabs(nbd)), 7) + 8;
    int nh = 0;
    hb[nh++] = H4(60, ci, sp, ne, 0);
    hb[nh++] = H4(61, ci, tlb, imin(sp, 7), 0);
    hb[nh++] = H4(62, ci, imin(lgq(iabs(rA)), 9), imin(lgq(iabs(rL)), 9), 0);
    hb[nh++] = H4(63, ci, lgq(nzt), sp, 0);
    hb[nh++] = H4(64, ci, lgq(iabs(rA) + iabs(rL)), sp, 0);
    hb[nh++] = H4(65, ci, nbb, imin(sp, 7), 0);
    hb[nh++] = H4(66, ci, 0, 0, 0);
    int dc = z->enc ? S[0] : 0;
    const int av = code_mag(z, z->enc ? iabs(dc - P) : 0, 0, hb, nh, SEL_D + (ci * 16 + sp) * 4, SEL2_D + (ci * 13 + lgq(nzt)) * 4, APM_D + (ci * 16 + sp) * 4, 2, ci * 16 + sp, -1, ci);
    int r = 0;
    if (av) {
      const int am = imin(av, 3);
      hs[0] = H4(74, ci, tlb, am, 0);
      hs[1] = H4(75, ci, sg3(rA) * 3 + sg3(rL), am, 0);
      hs[2] = H4(76, ci, nbb, am, 0);
      const int neg = code(z, z->enc ? dc < P : 0, hs, 3, SEL_S + 9 + ci, SEL2_S + 240 + ci * 4 + am, APM_S + 57 + ci * 4 + am, CAT_DS);
      r = neg ? -av : av;
    }
    dc = P + r;
    if (dc > 2047 || dc < -2047) { z->bad = 1; dc = 0; }
    R[0] = (i16)dc; rl->dres[cu] = (i16)r;
    i32 *g0 = rl->g + cu * 32;                       /* index 0 of the four border DCTs: the border means, which include DC */
    const i64 d0 = (i64)clamp15((i64)dc * q[0]) * 1024;
    i64 a1 = d0, a2 = d0, a3 = d0, a4 = d0;
    for (int k = 1; k < 8; k++) {
      const i64 mk = (k & 1) ? -(i64)MK[k] : (i64)MK[k], mg = (k & 1) ? -(i64)MG[k] : (i64)MG[k];
      a1 += mk * D[k * 8]; a2 += mk * D[k]; a3 += mg * D[k * 8]; a4 += mg * D[k];
    }
    g0[0] = (i32)a1; g0[8] = (i32)a2; g0[16] = (i32)a3; g0[24] = (i32)a4;
  }
  if (!z->enc) { memcpy(T, R, sizeof R); cp->mask[b] = zm; }
}

/* ---------- fast level: adaptive 16-symbol tables and an rANS coder ---------- */
/* A coefficient's size is one symbol out of 16:
     AC: 0, 1, 2, 3, 4-5, 6-7, 8-11, 12-15, 16-23, 24-31, 32-47, 48-63, 64-127, 128-255, 256-511, 512-1023
     DC: 0, 1, 2, 3, 4-5, 6-7, 8-11, 12-15, 16-31, 32-63, 64-127, ... 2048-4095      (distance from the prediction)
   and the bits that pick the value inside a range follow as single-bit decisions.
   Each context owns a table: 15 cumulative chances out of 32768 and a hit counter. A symbol is coded with the
   average of two tables, and both then move toward what was seen, quickly at first and more slowly later.
   The coder is rANS: decoding a symbol takes one multiplication and no division. rANS produces its output
   backwards, so the packer buffers the symbols of a run of blocks (a chunk) and writes them last to first.
   Three rANS states share the byte stream: two for the 16-symbol decisions, used in turn, and one for single
   bits. In the inner 7x7 all size symbols come first and the values follow, and the "nonzeros left" a symbol
   sees is one symbol behind, so most symbols need not wait for the one just before and the CPU can overlap them.
   Band data = chunks:  u32 blocks in the chunk | u32 state A | u32 state A' | u32 state B | 16-bit words (little-endian). */
enum {                                  /* where each group of tables starts; the sizes are the products on the right */
  CO_IA = 0,                            /* inner size: component, position, nonzeros left, neighbours' size */
  CO_IC = CO_IA + 3 * 49 * 13 * 12,     /* inner size: component, position, sizes next to it in this block, nonzeros left (coarse) */
  CO_EA = CO_IC + 3 * 49 * 17 * 5,      /* edge size: side+component, position, nonzeros left, prediction size */
  CO_EC = CO_EA + 6 * 7 * 8 * 11,       /* edge size: side+component, position, size of the inner coefficient beside it, the two edge sizes before */
  CO_NH = CO_EC + 6 * 7 * 16 * 16,      /* inner count / 4: component, neighbours' average */
  CO_NL = CO_NH + 3 * 51,               /* inner count % 4: component, count / 4, where the neighbours' average sits */
  CO_C0 = CO_NL + 3 * 16 * 6,           /* edge count: side+component, inner count, nonzeros in the adjacent line */
  CO_C1 = CO_C0 + 6 * 13 * 8,           /* edge count: side+component, above, left */
  CO_D = CO_C1 + 6 * 9 * 9,             /* DC size: component, how far the two predictions disagree */
  CO_PIA = CO_D + 3 * 16,               /* the four size contexts again without the position: a position's table starts as a copy of these */
  CO_PIC = CO_PIA + 3 * 13 * 12,
  CO_PEA = CO_PIC + 3 * 17 * 5,
  CO_PEC = CO_PEA + 6 * 8 * 11,
  CN_CDF = CO_PEC + 6 * 16 * 16
};
enum {                                  /* single-bit slots */
  BO_X = 0,                             /* bits inside a range: position in the block (192 of them), symbol, bit number, the first two bits */
  BO_SE = BO_X + 192 * 640,             /* edge sign: side+component, position, |prediction|, size */
  BO_SD = BO_SE + 6 * 7 * 8 * 3,        /* DC sign: component, signed disagreement, size */
  BN_SLOTS = BO_SD + 3 * 16 * 4
};
static const u16 ACB[16] = { 0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 256, 512 };       /* first value of each symbol's range */
static const u8 ACN[16] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 6, 7, 8, 9 };                  /* bits that pick the value inside it */
static const u16 DCB[16] = { 0, 1, 2, 3, 4, 6, 8, 12, 16, 32, 64, 128, 256, 512, 1024, 2048 };
static const u8 DCN[16] = { 0, 0, 0, 0, 1, 1, 2, 2, 4, 5, 6, 7, 8, 9, 10, 11 };
static const u16 CI_SIZE[16] = { 9631, 16442, 21258, 24664, 27073, 28776, 29981, 30833, 31436, 31863, 32165, 32379, 32530, 32638, 32714, 0x8000 };   /* starting tables: small sizes likelier */
static const u16 CI_13[16] = { 2520, 5040, 7561, 10081, 12601, 15122, 17642, 20163, 22683, 25203, 27724, 30244, 32765, 32766, 32767, 0x8000 };       /* 13, 4 and 8 equally likely symbols */
static const u16 CI_4[16] = { 8189, 16378, 24567, 32756, 32757, 32758, 32759, 32760, 32761, 32762, 32763, 32764, 32765, 32766, 32767, 0x8000 };
static const u16 CI_8[16] = { 4095, 8190, 12285, 16380, 20475, 24570, 28665, 32760, 32761, 32762, 32763, 32764, 32765, 32766, 32767, 0x8000 };

FINL int acsym(int a) { return a < 64 ? ACS[a] : 5 + bitlen((u32)a); }
FINL int dcsym(int a) { return a < 16 ? DCS[a] : 3 + bitlen((u32)a); }
FINL i32 clamp15i(i32 x) { return x > 32767 ? 32767 : (x < -32767 ? -32767 : x); }

/* ---- 16 lanes of 16 bits: NEON, SSE2 or plain C, all giving the same numbers ---- */
#if defined(IMGPACK_NEON)
typedef uint16x8_t V8;
#define V_LOAD(p) vld1q_u16(p)
#define V_STORE(p, v) vst1q_u16(p, v)
#define V_HAVG(a, b) vhaddq_u16(a, b)
static const u16 K15[8] = { 0xFFFF, 0xFFFF, 0xFFFF, 0xFFFF, 0xFFFF, 0xFFFF, 0xFFFF, 0x8000 };
FINL int v_below(V8 m0, V8 m1, u32 slot)        /* how many of the 15 cumulative chances are <= slot (lane 15, the counter, never is) */
{
  const V8 sv = vdupq_n_u16((u16)slot);
  return -(int)(i16)vaddvq_u16(vaddq_u16(vcleq_u16(m0, sv), vcleq_u16(m1, sv)));
}
FINL void cdf_adapt(Cdf *d, V8 v0, V8 v1, int s)       /* move the table toward symbol s; the step shrinks as the counter grows */
{
  const u32 n = d->c[15] & FCNT;
  const int16x8_t sh = vld1q_s16(RTV[n]);
  int16x8_t a0 = vreinterpretq_s16_u16(v0), a1 = vreinterpretq_s16_u16(v1);
  a0 = vaddq_s16(a0, vshlq_s16(vsubq_s16(vld1q_s16(TG[s]), a0), sh));
  a1 = vaddq_s16(a1, vshlq_s16(vsubq_s16(vld1q_s16(TG[s] + 8), a1), sh));
  a1 = vsetq_lane_s16((i16)(u16)(0x8000u | (n + (n < FCNT))), a1, 7);
  vst1q_s16((i16 *)d->c, a0); vst1q_s16((i16 *)d->c + 8, a1);
}
FINL void neigh_w(u8 *w, const i16 *A, const i16 *L, const i16 *AL, const i16 *AR)      /* per position: 2|above| + 2|left| + |above-left| + |above-right|, capped at 33 */
{
  const uint16x8_t cap = vdupq_n_u16(33);
  for (int i = 0; i < 64; i += 8) {
    const uint16x8_t a = vreinterpretq_u16_s16(vabsq_s16(vld1q_s16(A + i))), l = vreinterpretq_u16_s16(vabsq_s16(vld1q_s16(L + i)));
    const uint16x8_t d = vreinterpretq_u16_s16(vabsq_s16(vld1q_s16(AL + i))), e = vreinterpretq_u16_s16(vabsq_s16(vld1q_s16(AR + i)));
    vst1_u8(w + i, vmovn_u16(vminq_u16(vaddq_u16(vshlq_n_u16(vaddq_u16(a, l), 1), vaddq_u16(d, e)), cap)));
  }
}
#elif defined(IMGPACK_SSE2)
typedef __m128i V8;
#define V_LOAD(p) _mm_loadu_si128((const __m128i *)(p))
#define V_STORE(p, v) _mm_storeu_si128((__m128i *)(p), v)
#define V_HAVG(a, b) _mm_srli_epi16(_mm_add_epi16(a, b), 1)
FINL int v_below(V8 m0, V8 m1, u32 slot)
{
  const V8 sv = _mm_set1_epi16((short)slot);
  const u32 gt = (u32)_mm_movemask_epi8(_mm_packs_epi16(_mm_cmpgt_epi16(m0, sv), _mm_cmpgt_epi16(m1, sv)));   /* bit i: chance i is above slot */
  return ctz32(gt | 0x8000u);                           /* the chances rise, so the first one above slot is the count of those at or below it */
}
FINL void cdf_adapt(Cdf *d, V8 v0, V8 v1, int s)
{
  const u32 n = d->c[15] & FCNT;
  const __m128i sh = _mm_cvtsi32_si128((int)RT[n]);
  v0 = _mm_add_epi16(v0, _mm_sra_epi16(_mm_sub_epi16(V_LOAD(TG[s]), v0), sh));
  v1 = _mm_add_epi16(v1, _mm_sra_epi16(_mm_sub_epi16(V_LOAD(TG[s] + 8), v1), sh));
  v1 = _mm_insert_epi16(v1, (int)(0x8000u | (n + (n < FCNT))), 7);
  V_STORE(d->c, v0); V_STORE(d->c + 8, v1);
}
FINL void neigh_w(u8 *w, const i16 *A, const i16 *L, const i16 *AL, const i16 *AR)
{
  const __m128i z0 = _mm_setzero_si128(), cap = _mm_set1_epi16(33);
  for (int i = 0; i < 64; i += 8) {
    __m128i a = V_LOAD(A + i), l = V_LOAD(L + i), d = V_LOAD(AL + i), e = V_LOAD(AR + i);
    a = _mm_max_epi16(a, _mm_sub_epi16(z0, a)); l = _mm_max_epi16(l, _mm_sub_epi16(z0, l));
    d = _mm_max_epi16(d, _mm_sub_epi16(z0, d)); e = _mm_max_epi16(e, _mm_sub_epi16(z0, e));
    const __m128i s = _mm_min_epi16(_mm_add_epi16(_mm_slli_epi16(_mm_add_epi16(a, l), 1), _mm_add_epi16(d, e)), cap);
    _mm_storel_epi64((__m128i *)(w + i), _mm_packus_epi16(s, s));
  }
}
#else
typedef struct { u16 v[8]; } V8;
FINL V8 V_LOAD(const u16 *p) { V8 r; memcpy(r.v, p, 16); return r; }
FINL void V_STORE(u16 *p, V8 x) { memcpy(p, x.v, 16); }
FINL V8 V_HAVG(V8 a, V8 b) { V8 r; for (int i = 0; i < 8; i++) r.v[i] = (u16)(((u32)a.v[i] + b.v[i]) >> 1); return r; }
FINL int v_below(V8 m0, V8 m1, u32 slot)
{
  int n = 0;
  for (int i = 0; i < 8; i++) n += m0.v[i] <= slot;
  for (int i = 0; i < 7; i++) n += m1.v[i] <= slot;
  return n;
}
FINL void cdf_adapt(Cdf *d, V8 v0, V8 v1, int s)
{
  const u32 n = d->c[15] & FCNT; const int r = RT[n];
  for (int i = 0; i < 8; i++) v0.v[i] = (u16)(v0.v[i] + ((TG[s][i] - (int)v0.v[i]) >> r));
  for (int i = 0; i < 7; i++) v1.v[i] = (u16)(v1.v[i] + ((TG[s][8 + i] - (int)v1.v[i]) >> r));
  v1.v[7] = (u16)(0x8000u | (n + (n < FCNT)));
  V_STORE(d->c, v0); V_STORE(d->c + 8, v1);
}
FINL void neigh_w(u8 *w, const i16 *A, const i16 *L, const i16 *AL, const i16 *AR)
{
  for (int n = 0; n < 64; n++) { const int s = 2 * iabs(A[n]) + 2 * iabs(L[n]) + iabs(AL[n]) + iabs(AR[n]); w[n] = (u8)(s > 33 ? 33 : s); }
}
#endif

/* The coder's registers, held in locals while a row of blocks is coded: unpacking uses xa, xb and ip, packing uses rp. */
typedef struct { u32 xa, xa2, xb, par; const u8 *ip; u32 *rp; } FS;     /* xa: the A state for the next symbol, xa2: the other one; par: which of the two */

FINL u32 f_renorm(u32 x, const u8 **ip)         /* after a symbol: if the state ran low, shift in the next 16-bit word */
{
  const u8 *p = *ip;
  const u32 w = (u32)p[0] | ((u32)p[1] << 8), low = x < RANS_L;
  *ip = p + 2 * low;
  return low ? (x << 16) | w : x;
}
FINL int fsym1(FS *f, const int enc, int s, Cdf *a)             /* a 16-symbol decision from one table */
{
  const V8 a0 = V_LOAD(a->c), a1 = V_LOAD(a->c + 8);
  if (!enc) s = v_below(a0, a1, f->xa & (PTOT - 1));
  const u32 lo = s ? a->c[s - 1] : 0, fr = (s < 15 ? a->c[s] : PTOT) - lo;
  if (enc) { *f->rp++ = lo | (fr << 15) | (f->par << 30); f->par ^= 1; }
  else { const u32 nx = f_renorm(fr * (f->xa >> PB) + (f->xa & (PTOT - 1)) - lo, &f->ip); f->xa = f->xa2; f->xa2 = nx; }
  cdf_adapt(a, a0, a1, s);
  return s;
}
FINL int fsym2(FS *f, const int enc, int s, Cdf *a, Cdf *b)     /* a 16-symbol decision from the average of two tables */
{
  const V8 a0 = V_LOAD(a->c), a1 = V_LOAD(a->c + 8), b0 = V_LOAD(b->c), b1 = V_LOAD(b->c + 8);
  if (enc) {
    const u32 lo = s ? ((u32)a->c[s - 1] + b->c[s - 1]) >> 1 : 0, hi = s < 15 ? ((u32)a->c[s] + b->c[s]) >> 1 : PTOT;
    *f->rp++ = lo | ((hi - lo) << 15) | (f->par << 30); f->par ^= 1;
  } else {
    const V8 m0 = V_HAVG(a0, b0), m1 = V_HAVG(a1, b1);
    const u32 x = f->xa, slot = x & (PTOT - 1);
#if defined(IMGPACK_NEON)                    /* the symbol's range: the largest chance at or below slot, the smallest above it */
    const V8 sv = vdupq_n_u16((u16)slot);
    const V8 c0 = vcleq_u16(m0, sv), c1 = vcleq_u16(m1, sv);
    s = -(int)(i16)vaddvq_u16(vaddq_u16(c0, c1));
    const u32 lo = vmaxvq_u16(vmaxq_u16(vandq_u16(m0, c0), vandq_u16(m1, c1)));
    const u32 hi = vminvq_u16(vminq_u16(vorrq_u16(m0, c0), vorrq_u16(vandq_u16(m1, vld1q_u16(K15)), c1)));     /* lane 15 stands for the total, 32768 */
    const u32 nx = f_renorm((hi - lo) * (x >> PB) + slot - lo, &f->ip);
#else
    u16 mm[17];
    s = v_below(m0, m1, slot);
    mm[0] = 0; V_STORE(mm + 1, m0); V_STORE(mm + 9, m1); mm[16] = (u16)PTOT;
    const u32 lo = mm[s];
    const u32 nx = f_renorm((mm[s + 1] - lo) * (x >> PB) + slot - lo, &f->ip);
#endif
    f->xa = f->xa2; f->xa2 = nx;                /* the two A states take turns */
  }
  cdf_adapt(a, a0, a1, s); cdf_adapt(b, b0, b1, s);
  return s;
}
/* Tables whose context includes the position in the block have a parent: the same context pooled over all positions.
   For the first WARM blocks of a component in a band, a table used for the first time starts as a copy of its parent and
   the parents learn from every symbol. After that, all tables still unused are filled from their parents in one go
   (seed_tables) and the parents are not touched again, so the main path pays nothing for this. */
FINL int fsym2p(FS *f, const int enc, const int warm, int s, Cdf *a, Cdf *pa, Cdf *b, Cdf *pb)
{
  if (warm) {
    if (!(a->c[15] & FCNT) && (pa->c[15] & FCNT)) { *a = *pa; a->c[15] = (u16)(0x8000u | ((pa->c[15] & FCNT) < 4 ? (pa->c[15] & FCNT) : 4)); }
    if (!(b->c[15] & FCNT) && (pb->c[15] & FCNT)) { *b = *pb; b->c[15] = (u16)(0x8000u | ((pb->c[15] & FCNT) < 4 ? (pb->c[15] & FCNT) : 4)); }
  }
  s = fsym2(f, enc, s, a, b);
  if (warm) { cdf_adapt(pa, V_LOAD(pa->c), V_LOAD(pa->c + 8), s); cdf_adapt(pb, V_LOAD(pb->c), V_LOAD(pb->c + 8), s); }
  return s;
}
static void seed_group(Cdf *child, int groups, int stride, const Cdf *parent)
{
  for (int g = 0; g < groups; g++, child += stride)
    for (int k = 0; k < stride; k++) {
      const u32 n = parent[k].c[15] & FCNT;
      if (!(child[k].c[15] & FCNT) && n) { child[k] = parent[k]; child[k].c[15] = (u16)(0x8000u | (n < 4 ? n : 4)); }
    }
}
static NOINL void seed_tables(Cdf *cd, int ci)       /* the end of a component's warm-up */
{
  seed_group(cd + CO_IA + ci * (49 * 156), 49, 156, cd + CO_PIA + ci * 156);
  seed_group(cd + CO_IC + ci * (49 * 85), 49, 85, cd + CO_PIC + ci * 85);
  for (int kind = 0; kind < 2; kind++) {
    const int ki = kind * 3 + ci;
    seed_group(cd + CO_EA + ki * (7 * 88), 7, 88, cd + CO_PEA + ki * 88);
    seed_group(cd + CO_EC + ki * (7 * 256), 7, 256, cd + CO_PEC + ki * 256);
  }
}
FINL int fbit(FS *f, const int enc, int y, u32 *t)              /* a single-bit decision; the slot holds the chance of a 1 (16 bits) and a hit counter */
{
  const u32 v = *t, p = v >> 17, n = v & FCNT;                  /* p: out of 32768, always inside 16..32752 */
  if (enc) *f->rp++ = (y ? 0 : p) | ((y ? p : PTOT - p) << 15) | 0x80000000u;
  else {
    const u32 x = f->xb, slot = x & (PTOT - 1);
    y = slot < p;
    f->xb = f_renorm((y ? p : PTOT - p) * (x >> PB) + slot - (y ? 0 : p), &f->ip);
  }
  i32 q = (i32)(v >> 16);
  q += ((y ? 65504 : 32) - q) >> RT[n];
  *t = ((u32)q << 16) | (n + (n < FCNT));
  return y;
}
FINL int fraw(FS *f, const int enc, int y)                      /* a bit nothing predicts: stored as it is */
{
  if (enc) *f->rp++ = ((u32)y << 14) | (16384u << 15) | 0x80000000u;
  else {
    const u32 x = f->xb;
    y = (int)((x >> 14) & 1);
    f->xb = f_renorm(((x >> PB) << 14) | (x & 16383), &f->ip);
  }
  return y;
}
FINL int fextra(FS *f, const int enc, int a, u32 *t, int nb, int base)       /* the bits that pick a value inside a symbol's range, highest first */
{
  int v = 0, pre = 0;
  for (int k = 0; k < nb; k++) {
    const int bit = fbit(f, enc, enc ? (a >> (nb - 1 - k)) & 1 : 0, t + (k < 9 ? k : 9) * 4 + pre);
    v = v * 2 + bit;
    if (k == 0) pre = bit; else if (k == 1) pre = pre * 2 + bit;
  }
  return base + v;
}

/* Packing: turn the buffered symbols into rANS words, last symbol first, and append the chunk to the band's output. */
static void chunk_flush(Coder *z)
{
  const size_t n = z->nrec;
  if (!n || z->out.fail) return;
  if (z->out.cap - z->out.n < 16 + 2 * n && !buf_grow(&z->out, 16 + 2 * n)) return;
  u8 *base = z->out.d + z->out.n, *end = base + 16 + 2 * n, *p = end;
  const u32 *rec = z->rec;
  u32 xs[4] = { RANS_L, RANS_L, RANS_L, RANS_L };             /* A (two, taking turns), B */
  for (size_t i = n; i-- > 0;) {
    const u32 r = rec[i], st = r >> 30, fr = (r >> 15) & 0x7FFF, lo = r & 0x7FFF;
    u32 x = xs[st];
    if (x >= fr << 17) { p -= 2; p[0] = (u8)x; p[1] = (u8)(x >> 8); x >>= 16; }
#if IMGPACK_RECIP
    u32 qd = (u32)(((u64)x * RCP[fr]) >> 32), rem = x - qd * fr;      /* x / fr by multiplication: one short at most */
    if (rem >= fr) { qd++; rem -= fr; }
#else
    const u32 qd = x / fr, rem = x - qd * fr;
#endif
    xs[st] = (qd << PB) + rem + lo;
#ifdef IMGPACK_STATS
    z->cost[0] += 15.0 - log2((double)fr); z->cnt[0]++;
#endif
  }
  const size_t len = (size_t)(end - p);
  wr_u32(base, z->nblk); wr_u32(base + 4, xs[0]); wr_u32(base + 8, xs[1]); wr_u32(base + 12, xs[2]);
  memmove(base + 16, p, len);
  z->out.n += 16 + len; z->nrec = 0; z->nblk = 0;
}

/* Unpacking: read the next chunk's header. The chunk before must have ended with both states back at their start. */
static int chunk_begin(Coder *z)
{
  if (z->started && (z->xa != RANS_L || z->xa2 != RANS_L || z->xb != RANS_L)) return 0;
  if ((size_t)(z->dend - z->dp) < 16) return 0;
  z->nleft = rd_u32(z->dp); z->xa = rd_u32(z->dp + 4); z->xa2 = rd_u32(z->dp + 8); z->xb = rd_u32(z->dp + 12);
  z->dp += 16; z->started = 1;
  return z->nleft != 0 && z->xa >= RANS_L && z->xa2 >= RANS_L && z->xb >= RANS_L;
}

/* Unpacking: within TAILB bytes of the band's end, carry on in a zero-padded copy, so that no read can pass the input.
   Being called again means the data ran out before the blocks did: the band is damaged. */
static int tail_switch(Coder *z)
{
  if (z->tailmode) return 0;
  const size_t rem = (size_t)(z->dend - z->dp);
  if (rem) memcpy(z->tail, z->dp, rem);
  memset(z->tail + rem, 0, sizeof z->tail - rem);
  z->dp = z->tail; z->dend = z->tail + rem; z->dsafe = z->dend; z->tailmode = 1;
  return 1;
}

typedef struct {                        /* one component of one band */
  i16 *coef; u64 *mask; const u16 *q; const i32 *qr;
  Cdf *cd; u32 *bs; i32 *g; u8 *nz7, *nzr, *nzc;
  int bw, ci;
} FC;

/* Code one block. y0 is the first block row of this band: rows above it are never looked at. */
FINL void block_fast(Coder *z, FS *f, const FC *k, int bx, int by, int y0, const int enc, const int warm)
{
  const int bw = k->bw, ci = k->ci, up = by > y0;
  const size_t b = (size_t)by * (size_t)bw + (size_t)bx;
  const size_t cu = (size_t)(by & 1) * (size_t)bw + (size_t)bx, ab = (size_t)((by & 1) ^ 1) * (size_t)bw + (size_t)bx;   /* this block / the one above, in the two-row buffer */
  i16 *T = k->coef + b * 64;                    /* read when packing, filled when unpacking (it starts out all zero) */
  const u16 *q = k->q; const i32 *qr = k->qr;
  Cdf *cd = k->cd; u32 *bs = k->bs;
  u8 E[66];                                     /* symbols of the inner coefficients coded so far; 64 and 65 are spare */
  i32 colS[8], rowS[8], colA[8], rowA[8], er[8], ec[8];   /* weighted sums of the inner coefficients by column and row (A: alternating sign); dequantized top row and left column */
  u64 zm = enc ? k->mask[b] : 0;                /* which coefficients are nonzero, by zigzag index */
  int adj = 0;
  memset(E, 0, sizeof E);
  for (int i = 0; i < 8; i++) colS[i] = rowS[i] = colA[i] = rowA[i] = er[i] = ec[i] = 0;

  /* ---- how many of the 49 inner coefficients are nonzero: count / 4, then count % 4 ---- */
  const int nA = up ? k->nz7[b - bw] : 50, nL = bx ? k->nz7[b - 1] : 50;
  const int navg = (up && bx) ? (nA + nL + 1) >> 1 : (up ? nA : (bx ? nL : 50));
  int nz7 = enc ? popcount64(zm & ZM_INNER) : 0;
  {
    const int hi = fsym1(f, enc, nz7 >> 2, cd + CO_NH + ci * 51 + navg);
    int d = navg - 4 * hi + 1;
    d = d < 0 ? 0 : (d > 5 ? 5 : d);
    nz7 = hi * 4 + fsym1(f, enc, nz7 & 3, cd + CO_NL + (ci * 16 + hi) * 6 + d);
    if (nz7 > 49) { nz7 = 49; z->bad = 1; }
  }
  k->nz7[b] = (u8)nz7;

  /* ---- the inner coefficients, zigzag order, until the count is used up ---- */
  if (nz7) {
    u8 w8[64], pi[50], ps[50];                  /* pi, ps: position and symbol of each nonzero found */
    const i16 *A = up ? T - (size_t)bw * 64 : ZB, *L = bx ? T - 64 : ZB;
    const i16 *AL = (bx && up) ? A - 64 : ZB, *AR = (up && bx + 1 < bw) ? A + 64 : ZB;
    Cdf *ra = cd + CO_IA + ci * (49 * 156), *rc = cd + CO_IC + ci * (49 * 85);
    Cdf *pa = cd + CO_PIA + ci * 156, *pc = cd + CO_PIC + ci * 85;
    u32 *xt = bs + BO_X + ci * (49 * 640);
    int left = nz7, lag = nz7, nn = 0;
    neigh_w(w8, A, L, AL, AR);
    E[1] = E[8] = 16;                           /* "nothing beside it yet" for the first position */
    /* first the size symbol of every position. The "nonzeros left" a symbol sees is the count from before the
       previous symbol, and nothing here branches on a symbol, so consecutive symbols need not wait for each other. */
    for (int i = 0; i < 49 && left > 0; i++, ra += 156, rc += 85) {
      const int n = INT7[i];
      const int oa = LK12[lag] + WQT[w8[n]], oc = ((E[n - 1] + E[n - 8] + 1) >> 1) * 5 + LB5[lag];
      const int s = fsym2p(f, enc, warm, enc ? acsym(iabs(T[n])) : 0, ra + oa, pa + oa, rc + oc, pc + oc);
      const int nz = s != 0;
      E[n] = (u8)s; E[DUPA[i]] = (u8)s;           /* the copy stands in for a missing neighbour of a later position */
      if (!i) E[2] = (u8)s;                       /* the first position has two such */
      pi[nn] = (u8)i; ps[nn] = (u8)s;
      nn += nz; lag = left; left -= nz;
    }
    if (left) z->bad = 1;
    /* then, for each nonzero: the value inside its symbol's range, and its sign */
    for (int j = 0; j < nn; j++) {
      const int i = pi[j], s = ps[j], n = INT7[i], u = n & 7, v = n >> 3;
      const int a = s >= 4 ? fextra(f, enc, enc ? iabs(T[n]) : 0, xt + i * 640 + s * 40, ACN[s], ACB[s]) : s;
      const int val = fraw(f, enc, enc ? T[n] < 0 : 0) ? -a : a;            /* inner signs are unpredictable */
      const i32 d = clamp15i(val * (i32)q[n]), dv = MK[v] * d, du = MK[u] * d;
      if (!enc) { T[n] = (i16)val; zm |= (u64)1 << ZI7[i]; }
      colS[u] += dv; rowS[v] += du;
      colA[u] += (v & 1) ? -dv : dv; rowA[v] += (u & 1) ? -du : du;
      adj += ADJT[i];
    }
  }

  /* ---- top row and left column: predicted from the neighbour's touching pixel row ---- */
  for (int kind = 0; kind < 2; kind++) {
    u8 *nzE = kind ? k->nzc : k->nzr;
    const int step = kind ? 8 : 1, perp = kind ? 1 : 8, ki = kind * 3 + ci, have = kind ? bx > 0 : up;
    const i32 *G = have ? (kind ? k->g + (cu - 1) * 16 + 8 : k->g + ab * 16) : NULL;
    const i32 *sum = kind ? rowS : colS; i32 *ed = kind ? ec : er;
    int cnt = enc ? popcount64(zm & (kind ? ZM_COL : ZM_ROW)) : 0;
    {
      const int eA = up ? nzE[b - bw] : 8, eL = bx ? nzE[b - 1] : 8;
      cnt = fsym2(f, enc, cnt, cd + CO_C0 + (ki * 13 + LG[nz7]) * 8 + ((adj >> (kind * 4)) & 15), cd + CO_C1 + (ki * 9 + eA) * 9 + eL);
      if (cnt > 7) { cnt = 7; z->bad = 1; }
    }
    nzE[b] = (u8)cnt;
    Cdf *ea = cd + CO_EA + ki * (7 * 88), *ex = cd + CO_EC + ki * (7 * 256), *pea = cd + CO_PEA + ki * 88, *pex = cd + CO_PEC + ki * 256;
    u32 *xt = bs + BO_X + (147 + ki * 7) * 640, *se = bs + BO_SE + ki * (7 * 24);
    int left = cnt, pe = 0;                     /* pe: the two edge symbols before, each capped at 3 */
    for (int t = 1; t <= 7 && left > 0; t++, ea += 88, ex += 256, xt += 640, se += 24) {
      const int n = t * step;
      int pr = 0, pb = 0, a = 0, s = 0;
      if (have) {
        pr = (int)((((i64)G[t] - sum[t]) * qr[n] + ((i64)1 << 33)) >> 34);
        if (pr > 1023) pr = 1023; else if (pr < -1023) pr = -1023;
      }
      const int apr = iabs(pr);
      if (have) pb = PBT[apr > 17 ? 17 : apr];
      if (enc) { a = iabs(T[n]); s = acsym(a); }
      const int oa = left * 11 + pb, oc = E[n + perp] * 16 + pe;
      s = fsym2p(f, enc, warm, s, ea + oa, pea + oa, ex + oc, pex + oc);
      pe = (s > 3 ? 3 : s) * 4 + (pe >> 2);
      if (s) {
        a = s >= 4 ? fextra(f, enc, a, xt + s * 40, ACN[s], ACB[s]) : s;
        const int ref = pr < 0;                 /* the sign is coded as "agrees with the prediction or not" */
        const int neg = fbit(f, enc, enc ? (T[n] < 0) ^ ref : 0, se + (apr > 7 ? 7 : apr) * 3 + (s > 3 ? 3 : s) - 1) ^ ref;
        const int val = neg ? -a : a;
        if (!enc) { T[n] = (i16)val; zm |= (u64)1 << ZINV[n]; }
        ed[t] = clamp15i(val * (i32)q[n]); left--;
      }
    }
    if (left) z->bad = 1;
  }

  /* ---- DC: predicted so the block's border rows match the neighbours' on average ---- */
  {
    i32 sc = 0, sr = 0, scA = 0, srA = 0;
    for (int t = 1; t < 8; t++) {
      const i32 a = WD[t] * ec[t], e = WD[t] * er[t];
      sc += a; sr += e; scA += (t & 1) ? -a : a; srA += (t & 1) ? -e : e;
    }
    const int pt = up ? (int)((((i64)k->g[ab * 16] - sc) * qr[0] + ((i64)1 << 33)) >> 34) : 0;
    const int pl = bx ? (int)((((i64)k->g[(cu - 1) * 16 + 8] - sr) * qr[0] + ((i64)1 << 33)) >> 34) : 0;
    const int tl = (up && bx) ? pt - pl : 0, atl = iabs(tl);
    int P = (up && bx) ? (pt + pl + 1) >> 1 : pt + pl;
    if (P > 2047) P = 2047; else if (P < -2047) P = -2047;
    const int tq = (up && bx) ? TQT[atl > 65 ? 65 : atl] : ((up || bx) ? 14 : 15);
    int dc = enc ? T[0] : 0, r = dc - P, a = iabs(r);
    const int s = fsym1(f, enc, enc ? dcsym(a) : 0, cd + CO_D + ci * 16 + tq);
    if (s) {
      a = s >= 4 ? fextra(f, enc, a, bs + BO_X + (189 + ci) * 640 + s * 40, DCN[s], DCB[s]) : s;
      const int tlb = (tl < 0 ? -1 : 1) * TLT[atl > 9 ? 9 : atl] + 8;
      r = fbit(f, enc, enc ? r < 0 : 0, bs + BO_SD + (ci * 16 + tlb) * 4 + (s > 3 ? 3 : s)) ? -a : a;
    } else r = 0;
    dc = P + r;
    if (dc > 2047 || dc < -2047) { z->bad = 1; dc = 0; }
    if (!enc) { T[0] = (i16)dc; k->mask[b] = zm; }
    i32 *g = k->g + cu * 16;                    /* 1-D DCT of this block's bottom pixel row and right pixel column, for the blocks below and to the right */
    const i32 d0 = clamp15i(dc * (i32)q[0]) * 1024;
    g[0] = d0 + scA; g[8] = d0 + srA;
    for (int t = 1; t < 8; t++) { g[t] = 1024 * er[t] + colA[t]; g[8 + t] = 1024 * ec[t] + rowA[t]; }
  }
}

/* All block rows of one component of a band. Chunks are closed and opened between blocks. */
FINL void fast_rows(Band *bd, int c, int y0, int y1, const int enc)
{
  Coder *z = &bd->z; Model *m = bd->m; const Jpg *j = m->j; const Comp *cp = &j->c[c];
  FC k; FS f;
  k.coef = cp->coef; k.mask = cp->mask; k.q = j->q[cp->tq]; k.qr = j->qr[cp->tq];
  k.cd = z->cd; k.bs = z->bs; k.g = bd->r[c].g; k.nz7 = m->nz7[c]; k.nzr = m->nzr[c]; k.nzc = m->nzc[c];
  k.bw = cp->bw; k.ci = c > 2 ? 0 : c;
  f.xa = z->xa; f.xa2 = z->xa2; f.xb = z->xb; f.par = z->par; f.ip = z->dp; f.rp = enc ? z->rec + z->nrec : NULL;
  long done = 0;                                /* blocks of this component coded so far in this band */
  for (int by = y0; by < y1 && !z->bad; by++) {
    for (int bx = 0; bx < k.bw; bx++, done++) {
      if (enc) {
        if ((size_t)(f.rp - z->rec) + MAXSYM > REC_CAP) {
          z->nrec = (size_t)(f.rp - z->rec); chunk_flush(z); f.rp = z->rec; f.par = 0;
          if (z->out.fail) return;
        }
        z->nblk++;
      } else {
        if (!z->nleft || f.ip > z->dsafe) {
          z->xa = f.xa; z->xa2 = f.xa2; z->xb = f.xb; z->dp = f.ip;
          if ((f.ip > z->dsafe && !tail_switch(z)) || (!z->nleft && !chunk_begin(z))) { z->bad = 1; return; }
          f.xa = z->xa; f.xa2 = z->xa2; f.xb = z->xb; f.ip = z->dp;
        }
        z->nleft--;
      }
      if (done < WARM) block_fast(z, &f, &k, bx, by, y0, enc, 1);
      else { if (done == WARM) seed_tables(k.cd, k.ci); block_fast(z, &f, &k, bx, by, y0, enc, 0); }
    }
  }
  z->xa = f.xa; z->xa2 = f.xa2; z->xb = f.xb; z->par = f.par; z->dp = f.ip;
  if (enc) z->nrec = (size_t)(f.rp - z->rec);
}
/* the same code, specialized once for packing and once for unpacking */
static NOINL void fast_rows_enc(Band *bd, int c, int y0, int y1) { fast_rows(bd, c, y0, y1, 1); }
static NOINL void fast_rows_dec(Band *bd, int c, int y0, int y1) { fast_rows(bd, c, y0, y1, 0); }

/* ---------- bands ---------- */
static int model_init(Model *m, const Jpg *j)
{
  m->j = j;
  for (int c = 0; c < j->nc; c++) {
    const size_t nb = (size_t)j->c[c].bw * (size_t)j->c[c].bh;
    m->nz7[c] = (u8 *)calloc(nb, 1); m->nzr[c] = (u8 *)calloc(nb, 1); m->nzc[c] = (u8 *)calloc(nb, 1);
    if (!m->nz7[c] || !m->nzr[c] || !m->nzc[c]) return 0;
    const Comp *c0 = &j->c[0], *cp = &j->c[c];
    m->lumaok[c] = j->nc == 3 && c > 0 && c0->h % cp->h == 0 && c0->v % cp->v == 0 && (c0->h / cp->h) * (c0->v / cp->v) <= 4;
  }
  m->cbok = j->nc == 3 && j->c[1].bw == j->c[2].bw && j->c[1].bh == j->c[2].bh;
  return 1;
}
static void model_free(Model *m) { for (int c = 0; c < 4; c++) { free(m->nz7[c]); free(m->nzr[c]); free(m->nzc[c]); } }

static int coder_init(Coder *z, int level, int enc, const u8 *in, size_t il)
{
  memset(z, 0, sizeof *z);
  z->enc = enc; z->in = in; z->il = il; z->x2 = 0xFFFFFFFFu;
  if (level == IMGPACK_MAX) {
    const size_t nt = (size_t)NI << TBITS;
    z->tab = (u32 *)malloc(nt * sizeof(u32));
    z->mw = (i32 *)malloc(sizeof(i32) * NSEL * NI); z->mw2 = (i32 *)malloc(sizeof(i32) * NSEL2 * NI);
    z->mf = (i32 *)malloc(sizeof(i32) * NCAT * 2); z->apm = (u16 *)malloc(sizeof(u16) * NAPM * 33); z->apm2 = (u16 *)malloc(sizeof(u16) * 4096 * 33);
    if (!z->tab || !z->mw || !z->mw2 || !z->mf || !z->apm || !z->apm2) return 0;
    for (size_t k = 0; k < nt; k++) z->tab[k] = 0x80000000u;
    for (int i = 0; i < NSEL * NI; i++) z->mw[i] = W0;
    for (int i = 0; i < NSEL2 * NI; i++) z->mw2[i] = W0;
    for (int i = 0; i < NCAT * 2; i++) z->mf[i] = 32768;
    for (int i = 0; i < NAPM; i++) for (int k = 0; k < 33; k++) z->apm[i * 33 + k] = (u16)(squash_calc((k - 16) * 128) * 16);
    for (int i = 0; i < 4096; i++) for (int k = 0; k < 33; k++) z->apm2[i * 33 + k] = (u16)(squash_calc((k - 16) * 128) * 16);
  } else {
    z->cd = (Cdf *)malloc(sizeof(Cdf) * CN_CDF); z->bs = (u32 *)malloc(sizeof(u32) * BN_SLOTS);
    if (enc) z->rec = (u32 *)malloc(sizeof(u32) * REC_CAP);
    if (!z->cd || !z->bs || (enc && !z->rec)) return 0;
    for (int k = 0; k < CO_NH; k++) memcpy(z->cd[k].c, CI_SIZE, sizeof(Cdf));
    for (int k = CO_NH; k < CO_NL; k++) memcpy(z->cd[k].c, CI_13, sizeof(Cdf));
    for (int k = CO_NL; k < CO_C0; k++) memcpy(z->cd[k].c, CI_4, sizeof(Cdf));
    for (int k = CO_C0; k < CO_D; k++) memcpy(z->cd[k].c, CI_8, sizeof(Cdf));
    for (int k = CO_D; k < CN_CDF; k++) memcpy(z->cd[k].c, CI_SIZE, sizeof(Cdf));
    for (int k = 0; k < BN_SLOTS; k++) z->bs[k] = 0x80000000u;
    z->xa = z->xa2 = z->xb = RANS_L;
    if (!enc) {
      z->dp = in; z->dend = in + il;
      if (il > TAILB) z->dsafe = z->dend - TAILB; else tail_switch(z);
    }
    return 1;
  }
  if (!enc) for (int i = 0; i < 4; i++) z->x = (z->x << 8) | (z->ip < il ? in[z->ip++] : 0);
  return 1;
}

static void band_release(Band *bd)       /* frees working memory, keeps the outputs */
{
  Coder *z = &bd->z;
  free(z->tab); free(z->mw); free(z->mw2); free(z->mf); free(z->apm); free(z->apm2); free(z->cd); free(z->bs); free(z->rec);
  z->tab = NULL; z->mw = z->mw2 = z->mf = NULL; z->apm = z->apm2 = NULL; z->cd = NULL; z->bs = NULL; z->rec = NULL;
  for (int c = 0; c < 4; c++) {
    Roll *r = &bd->r[c];
    free(r->dres); free(r->g); free(r->eres);
    r->dres = NULL; r->g = NULL; r->eres = NULL;
  }
}

/* Pack or unpack the coefficients of one band. */
static void band_model(Band *bd)
{
  Model *m = bd->m; const Jpg *j = m->j;
  const int max = m->level == IMGPACK_MAX;
  int ok = coder_init(&bd->z, m->level, bd->enc, bd->in, bd->il);
  for (int c = 0; ok && c < j->nc; c++) {
    const size_t n2 = (size_t)j->c[c].bw * 2; Roll *r = &bd->r[c];
    r->g = (i32 *)calloc(n2 * (max ? 32 : 16), sizeof(i32));
    if (max) { r->dres = (i16 *)calloc(n2, sizeof(i16)); r->eres = (u8 *)calloc(n2 * 16, 1); }
    ok = r->g && (!max || (r->dres && r->eres));
  }
  if (!ok) { band_release(bd); bd->state = BAND_NOMEM; return; }
  for (int c = 0; c < j->nc && !bd->z.bad && !bd->z.out.fail; c++) {
    const Comp *cp = &j->c[c];
    const int y0 = bd->r0 * cp->v, y1 = bd->r1 * cp->v;
    if (max) { for (int by = y0; by < y1; by++) for (int bx = 0; bx < cp->bw; bx++) code_block_max(bd, c, bx, by, y0); }
    else if (bd->enc) fast_rows_enc(bd, c, y0, y1);
    else fast_rows_dec(bd, c, y0, y1);
  }
  if (max) { if (bd->enc) for (int i = 0; i < 4; i++) { buf_put(&bd->z.out, (u8)(bd->z.x1 >> 24)); bd->z.x1 <<= 8; } }
  else if (bd->enc) chunk_flush(&bd->z);
  else if (bd->z.nleft || bd->z.xa != RANS_L || bd->z.xa2 != RANS_L || bd->z.xb != RANS_L || bd->z.dp != bd->z.dend) bd->z.bad = 1;   /* the band must end exactly where its data does */
  bd->state = bd->z.out.fail ? BAND_NOMEM : (bd->z.bad ? BAND_BAD : BAND_OK);
  band_release(bd);
}

/* Packing: first prove that this band's part of the scan comes back bit for bit from the coefficients, then code it. */
static void task_pack(Band *bd)
{
  Model *m = bd->m; const Jpg *j = m->j;
  const size_t off = m->hand[bd->k].off, end = bd->k + 1 < m->nb ? m->hand[bd->k + 1].off : m->scan_len;
  Buf t = { 0, 0, 0, 0 };
  const int same = end >= off
    && scan_encode_range(j, m->he, (long)bd->r0 * j->mcux, (long)bd->r1 * j->mcux, m->hand[bd->k].nb, m->hand[bd->k].hi, bd->k + 1 == m->nb, m->pad, m->rstpad, &t)
    && t.n == end - off && (!t.n || !memcmp(t.d, m->scan + off, t.n));
  const int nomem = t.fail;
  free(t.d);
  if (!same) { bd->state = nomem ? BAND_NOMEM : BAND_BAD; return; }
  band_model(bd);
}

/* Unpacking, second pass: rebuild this band's scan bytes from the coefficients. */
static void task_huff(Band *bd)
{
  Model *m = bd->m; const Jpg *j = m->j;
  if (!scan_encode_range(j, m->he, (long)bd->r0 * j->mcux, (long)bd->r1 * j->mcux, bd->hnb, bd->hhi, bd->k + 1 == m->nb, m->pad, m->rstpad, &bd->hbuf))
    bd->state = bd->hbuf.fail ? BAND_NOMEM : BAND_BAD;
}

/* ---------- running the bands on several threads ---------- */
static int cpu_count(void)
{
#ifndef IMGPACK_NO_THREADS
  const long n = sysconf(_SC_NPROCESSORS_ONLN);
  return n < 1 ? 1 : (n > 64 ? 64 : (int)n);
#else
  return 1;
#endif
}

#ifndef IMGPACK_NO_THREADS
typedef struct { Band *bands; int n, next; void (*fn)(Band *); pthread_mutex_t mu; } Pool;

static void *pool_worker(void *arg)      /* take the next band nobody has started, until none are left */
{
  Pool *p = (Pool *)arg;
  for (;;) {
    pthread_mutex_lock(&p->mu);
    const int i = p->next < p->n ? p->next++ : -1;
    pthread_mutex_unlock(&p->mu);
    if (i < 0) return NULL;
    p->fn(&p->bands[i]);
  }
}
#endif

static void run_bands(Band *bands, int n, int threads, void (*fn)(Band *))
{
#ifndef IMGPACK_NO_THREADS
  const int want = threads < n ? threads : n;
  Pool p; p.bands = bands; p.n = n; p.next = 0; p.fn = fn;
  if (want > 1 && pthread_mutex_init(&p.mu, NULL) == 0) {
    pthread_t th[64]; int started = 0;
    for (int i = 1; i < want && started < 64; i++) if (pthread_create(&th[started], NULL, pool_worker, &p) == 0) started++;
    pool_worker(&p);                     /* this thread works too, and covers any thread that failed to start */
    for (int i = 0; i < started; i++) pthread_join(th[i], NULL);
    pthread_mutex_destroy(&p.mu);
    return;
  }
#else
  (void)threads;
#endif
  for (int i = 0; i < n; i++) fn(&bands[i]);
}

int imgpack_debug_bands = 0;              /* tuning hook: force a band count when packing */

static int pick_bands(const Jpg *j, int level)
{
  u64 tot = 0;
  for (int i = 0; i < j->nc; i++) tot += (u64)j->c[i].bw * (u64)j->c[i].bh;
  int nb = (int)(tot / BAND_BLOCKS);
  if (level == IMGPACK_FAST && nb < 2 && tot >= BAND_BLOCKS / 2) nb = 2;      /* the fast level uses a second core from about 1.4 megapixels up */
  if (nb > MAX_BANDS) nb = MAX_BANDS;
  if (imgpack_debug_bands > 0) nb = imgpack_debug_bands;
  if (nb > j->mcuy) nb = j->mcuy;
  if (nb > 255) nb = 255;
  return nb < 1 ? 1 : nb;
}

static void set_bands(Band *bands, int nb, Model *m, const Jpg *j, int enc)
{
  for (int i = 0; i < nb; i++) {
    bands[i].m = m; bands[i].k = i; bands[i].enc = enc;
    bands[i].r0 = (int)((i64)i * j->mcuy / nb); bands[i].r1 = (int)((i64)(i + 1) * j->mcuy / nb);
  }
}

static int bands_result(const Band *bands, int nb)
{
  int rc = IMGPACK_OK;
  for (int i = 0; i < nb; i++) {
    if (bands[i].state == BAND_NOMEM) rc = IMGPACK_ERR_MEMORY;
    else if (bands[i].state != BAND_OK && rc == IMGPACK_OK) rc = IMGPACK_ERR_DAMAGED;
  }
  return rc;
}

/* ---------- container ---------- */

/* Try to repack the JPEG at d. Returns 1 and appends a chunk to out, or 0 if it must be stored raw
   (not a JPEG this codec can rebuild exactly, or not enough memory to model it). */
static int jpeg_encode_chunk(const u8 *d, size_t n, Buf *out, size_t *used, int level, int threads)
{
  Jpg j; size_t endpos = 0; int ok = 0;
  if (!jpg_parse(d, n, &j)) return 0;
  const int nb = pick_bands(&j, level);
  Band *bands = (Band *)calloc((size_t)nb, sizeof(Band));
  Hand *hand = (Hand *)calloc((size_t)nb, sizeof(Hand));
  int *rows = (int *)calloc((size_t)nb, sizeof(int));
  HEnc *he = (HEnc *)malloc(8 * sizeof(HEnc));
  Model m; memset(&m, 0, sizeof m);
  if (bands && hand && rows && he && jpg_alloc(&j) && model_init(&m, &j)) {
    set_bands(bands, nb, &m, &j, 1);
    for (int i = 0; i < nb; i++) rows[i] = bands[i].r0;
    m.level = level; m.nb = nb; m.he = he; m.hand = hand; m.scan = d + j.hdr_len;
    if (scan_decode(d, n, &j, &endpos, &m.pad, &m.rstpad, rows, nb, hand)) {
      m.scan_len = endpos - j.hdr_len;
      henc_build(&j, he);
      run_bands(bands, nb, threads, task_pack);
      ok = bands_result(bands, nb) == IMGPACK_OK;
      if (ok) {
        buf_put(out, 1); buf_u32(out, (u32)j.hdr_len); buf_write(out, d, j.hdr_len);
        buf_put(out, (u8)m.pad); buf_put(out, (u8)((m.rstpad & 1) | (level << 1))); buf_put(out, (u8)nb);
        for (int i = 0; i < nb; i++) { buf_u32(out, (u32)bands[i].z.out.n); buf_put(out, (u8)hand[i].nb); buf_put(out, (u8)hand[i].hi); }
        for (int i = 0; i < nb; i++) buf_write(out, bands[i].z.out.d, bands[i].z.out.n);
        ok = !out->fail;
#ifdef IMGPACK_STATS
        for (int i = 0; i < nb; i++) for (int k = 0; k < NCAT; k++) { imgpack_stat_cost[k] += bands[i].z.cost[k]; imgpack_stat_cnt[k] += bands[i].z.cnt[k]; }
#endif
      }
    }
  }
  if (bands) for (int i = 0; i < nb; i++) free(bands[i].z.out.d);
  free(bands); free(hand); free(rows); free(he); model_free(&m); jpg_free(&j);
  if (ok) *used = endpos;
  return ok;
}

static int jpeg_decode_chunk(const u8 *p, size_t n, size_t *used, Buf *out, int threads)
{
  if (n < 13) return IMGPACK_ERR_DAMAGED;
  const size_t hl = rd_u32(p);
  if (hl > n - 13) return IMGPACK_ERR_DAMAGED;
  const u8 *hdr = p + 4; Jpg j;
  if (!jpg_parse(hdr, hl, &j) || j.hdr_len != hl) return IMGPACK_ERR_DAMAGED;
  const int pad = hdr[hl], flags = hdr[hl + 1], nb = hdr[hl + 2], level = (flags >> 1) & 3;
  size_t pos = hl + 7, tot = 0;
  if (nb < 1 || nb > j.mcuy || (level != IMGPACK_FAST && level != IMGPACK_MAX) || (size_t)nb * 6 > n - pos) return IMGPACK_ERR_DAMAGED;
  const u8 *bt = p + pos;                 /* per band: u32 coded length, u8 bits used, u8 their value */
  pos += (size_t)nb * 6;
  for (int i = 0; i < nb; i++) { const size_t l = rd_u32(bt + 6 * i); if (l > n - pos - tot) return IMGPACK_ERR_DAMAGED; tot += l; }
  int rc = IMGPACK_OK;
  Band *bands = (Band *)calloc((size_t)nb, sizeof(Band));
  HEnc *he = (HEnc *)malloc(8 * sizeof(HEnc));
  Model m; memset(&m, 0, sizeof m);
  if (!bands || !he || !jpg_alloc(&j) || !model_init(&m, &j)) rc = IMGPACK_ERR_MEMORY;
  else {
    size_t off = pos;
    set_bands(bands, nb, &m, &j, 0);
    m.level = level; m.nb = nb; m.he = he; m.pad = pad; m.rstpad = flags & 1;
    henc_build(&j, he);
    for (int i = 0; i < nb; i++) {
      bands[i].in = p + off; bands[i].il = rd_u32(bt + 6 * i); off += bands[i].il;
      bands[i].hnb = bt[6 * i + 4] & 7; bands[i].hhi = bt[6 * i + 5] & ((1 << bands[i].hnb) - 1);
    }
    run_bands(bands, nb, threads, band_model);
    rc = bands_result(bands, nb);
    if (rc == IMGPACK_OK) { run_bands(bands, nb, threads, task_huff); rc = bands_result(bands, nb); }
    if (rc == IMGPACK_OK) { buf_write(out, hdr, hl); for (int i = 0; i < nb; i++) buf_write(out, bands[i].hbuf.d, bands[i].hbuf.n); }
  }
  if (bands) for (int i = 0; i < nb; i++) free(bands[i].hbuf.d);
  free(bands); free(he); model_free(&m); jpg_free(&j);
  *used = pos + tot;
  return rc;
}

static void put_head(Buf *out, const u8 *d, size_t n) { buf_write(out, (const u8 *)"IMP4", 4); buf_u32(out, (u32)n); buf_u32(out, crc32(d, n)); }
static void put_raw(Buf *out, const u8 *d, size_t n) { buf_put(out, 0); buf_u32(out, (u32)n); buf_write(out, d, n); }

int imgpack_compress(const uint8_t *d, size_t n, uint8_t **outp, size_t *out_len, int level, int threads, int verify)
{
  if (!outp || !out_len || (!d && n) || n >= 0xFFFFFFFFu) return IMGPACK_ERR_ARGS;
  ensure_tables();
  if (level != IMGPACK_MAX) level = IMGPACK_FAST;
  if (threads <= 0) threads = cpu_count();
  Buf out = { 0, 0, 0, 0 };
  put_head(&out, d, n);
  size_t pos = 0, raw = 0;
  while (pos + 3 < n) {
    if (d[pos] == 0xFF && d[pos + 1] == 0xD8 && d[pos + 2] == 0xFF) {
      Buf jc = { 0, 0, 0, 0 }; size_t used = 0;
      if (jpeg_encode_chunk(d + pos, n - pos, &jc, &used, level, threads)) {
        if (pos > raw) put_raw(&out, d + raw, pos - raw);
        buf_write(&out, jc.d, jc.n); free(jc.d);
        pos += used; raw = pos;
        continue;
      }
      free(jc.d);
    }
    const u8 *nx = (const u8 *)memchr(d + pos + 1, 0xFF, n - pos - 1);
    pos = nx ? (size_t)(nx - d) : n;
  }
  if (n > raw) put_raw(&out, d + raw, n - raw);
  if (verify && !out.fail) {
    uint8_t *chk = NULL; size_t cn = 0;
    const int same = imgpack_decompress(out.d, out.n, &chk, &cn, threads) == IMGPACK_OK && cn == n && (!n || !memcmp(chk, d, n));
    free(chk);
    if (!same) { out.n = 0; put_head(&out, d, n); if (n) put_raw(&out, d, n); }      /* store unchanged */
  }
  if (out.fail) { free(out.d); return IMGPACK_ERR_MEMORY; }
  *outp = out.d; *out_len = out.n;
  return IMGPACK_OK;
}

int imgpack_decompress(const uint8_t *d, size_t n, uint8_t **outp, size_t *out_len, int threads)
{
  if (!outp || !out_len || (!d && n)) return IMGPACK_ERR_ARGS;
  if (n < 12 || memcmp(d, "IMP4", 4)) return IMGPACK_ERR_DAMAGED;
  ensure_tables();
  if (threads <= 0) threads = cpu_count();
  const size_t total = rd_u32(d + 4); const u32 crc = rd_u32(d + 8);
  Buf out = { 0, 0, 0, 0 };
  size_t p = 12; int rc = IMGPACK_OK;
  while (rc == IMGPACK_OK && out.n < total) {
    if (p >= n) { rc = IMGPACK_ERR_DAMAGED; break; }
    const int type = d[p++];
    if (type == 0) {
      if (n - p < 4) { rc = IMGPACK_ERR_DAMAGED; break; }
      const size_t len = rd_u32(d + p); p += 4;
      if (!len || len > n - p || len > total - out.n) { rc = IMGPACK_ERR_DAMAGED; break; }
      buf_write(&out, d + p, len); p += len;
    } else if (type == 1) {
      size_t used = 0;
      rc = jpeg_decode_chunk(d + p, n - p, &used, &out, threads);
      p += used;
    } else rc = IMGPACK_ERR_DAMAGED;
    if (out.fail) rc = IMGPACK_ERR_MEMORY;
  }
  if (rc == IMGPACK_OK && (out.n != total || crc32(out.d, out.n) != crc)) rc = IMGPACK_ERR_DAMAGED;
  if (rc != IMGPACK_OK) { free(out.d); return rc; }
  *outp = out.d; *out_len = out.n;
  return IMGPACK_OK;
}

void imgpack_free(uint8_t *p) { free(p); }

size_t imgpack_original_size(const uint8_t *d, size_t n) { return (d && n >= 12 && !memcmp(d, "IMP4", 4)) ? (size_t)rd_u32(d + 4) : 0; }
