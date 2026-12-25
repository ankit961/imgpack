/* imgpack.c -- lossless repacker for JPEG and PNG files
 *
 * Makes a baseline JPEG or a PNG smaller and gives back the identical file, byte for byte.
 * See imgpack.h for the API.
 *
 * How it works (JPEG; the PNG part has its own description further down)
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
 *   Files it cannot rebuild exactly (progressive or arithmetic JPEG, damaged scans, other
 *   data) are stored unchanged, so every input round-trips. A second JPEG appended to the
 *   first (gain map, depth map) is repacked too.
 *
 * PNG: the deflate layer is undone, the pixels are coded with a pixel model and the same coder as
 * the fast JPEG level, and the unpacker redoes the deflate step exactly as the original program
 * did it (see "PNG" below). At IMGPACK_MAX the pixel model feeds the mixing coder of the max
 * JPEG level instead, and all three ways of describing the deflate stream are tried. Bands of rows
 * that are mostly flat colour (screenshots, drawings) are coded as drawings: tokens for a pixel
 * that equals a neighbour, a colour seen before, or a run copied from further back. A band of a
 * picture that was a JPEG once, which shows in every pixel being an output of the JPEG colour
 * conversion, is coded as the Y, Cb and Cr that the pixels came from. The max level has a second
 * pixel model for photographs, built on a linear prediction that is the least-squares fit to the
 * band so far.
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
 *   chunk 3: a PNG (layout at "PNG: the chunk"); chunk 2 is the PNG coding of the first release with PNG support,
 *            which is still unpacked but no longer written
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
#define TBITS 18            /* max level: log2 of slots per context table (1 MB a table; per thread 12 for a JPEG, 16 for a PNG) */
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
#define NI 16               /* max level: most mixer inputs (JPEG uses 12, PNG 16) */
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

static void png_tables(void);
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
  png_tables();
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
  int enc, bad, lr;                             /* lr: max level, the mixers' learning rate */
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
  const int err = ((y << 12) - SQUASH(d1)) * z->lr, err2 = ((y << 12) - SQUASH(d2)) * z->lr, ef = ((y << 12) - pm) * FLR;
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

static int coder_init_n(Coder *z, int level, int enc, const u8 *in, size_t il, int ntab, int lr)       /* ntab, lr: max level, context tables and learning rate */
{
  memset(z, 0, sizeof *z);
  z->enc = enc; z->in = in; z->il = il; z->x2 = 0xFFFFFFFFu; z->lr = lr;
  if (level == IMGPACK_MAX) {
    const size_t nt = (size_t)ntab << TBITS;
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
static int coder_init(Coder *z, int level, int enc, const u8 *in, size_t il) { return coder_init_n(z, level, enc, in, il, 12, MIXLR); }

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

/* ====================================================================================================
   PNG
   A PNG holds its pixels as rows of bytes, each row run through one of five simple filters, and the result
   compressed with deflate (zlib). To repack one, the deflate layer is undone and the pixels are coded with
   a model made for pixels. To get the identical file back, the unpacker must redo the deflate step exactly
   as the original program did it: the same literals and matches (the tokens), cut into the same blocks with
   the same code lengths. Three ways to record the tokens, and the packer keeps the smallest result:
     A  the compressor's own choices are recomputed from the pixels. If the PNG was written with zlib (most are),
        the recipe is a few bytes: level, strategy, memory level, window. The same is done for miniz at its
        fastest setting, which browsers use. Places where the stream differs from what the compressor would
        have done are listed as corrections.
     C  for a stream from another compressor: every pixel is coded as in A, and each token is described against
        a search of the data that both sides run (nearly always "the longest match found, at full length").
     B  the tokens are coded as they are, and only the literal bytes go through the pixel model. Best where
        copying beats predicting: drawings, screenshots.
   The packer rebuilds the compressed stream from the recorded tokens and compares it with the original
   before it accepts any of this; a PNG that cannot be reproduced is stored unchanged.
   ==================================================================================================== */

#ifndef PNG_MAX_FILT
#define PNG_MAX_FILT ((size_t)1 << 29)      /* PNGs with more filtered bytes than this are stored unchanged (about 170 megapixels of 8-bit RGB) */
#endif
#ifndef PNG_BAND_BYTES
#define PNG_BAND_BYTES ((size_t)2 << 20)    /* mode A: give each band (and thread) at least this many filtered bytes */
#endif
#define ZPAD 320                            /* spare bytes after the filtered data: zlib's match search looks up to 258 bytes past the end */

typedef struct {
  u32 w, h; int depth, ctype, interlace, chans, bpp;       /* bpp: bytes per filter unit, at least 1 */
  size_t idat_first, idat_end, used;                        /* offsets: the first IDAT chunk, the byte after the last one, the byte after IEND */
  size_t zlen, nfilt;                                       /* compressed and filtered sizes */
  u32 nidat, idat_size; int idat_even;                      /* IDAT chunks: how many, the size of the first, whether all but the last have that size */
} Png;

static u32 be32(const u8 *p) { return ((u32)p[0] << 24) | ((u32)p[1] << 16) | ((u32)p[2] << 8) | p[3]; }
static void buf_be32(Buf *b, u32 v) { buf_put(b, (u8)(v >> 24)); buf_put(b, (u8)(v >> 16)); buf_put(b, (u8)(v >> 8)); buf_put(b, (u8)v); }
static void buf_var(Buf *b, u32 v) { while (v >= 128) { buf_put(b, (u8)(v | 128)); v >>= 7; } buf_put(b, (u8)v); }
static int rd_var(const u8 **p, const u8 *end, u32 *v)      /* 0 if the number runs past end */
{
  u32 r = 0;
  for (int s = 0; s < 35; s += 7) {
    if (*p >= end) return 0;
    const u8 c = *(*p)++;
    r |= (u32)(c & 127) << s;
    if (!(c & 128)) { *v = r; return 1; }
  }
  return 0;
}

static const u8 A7X0[7] = { 0, 4, 0, 2, 0, 1, 0 }, A7DX[7] = { 8, 8, 4, 4, 2, 2, 1 }, A7Y0[7] = { 0, 0, 4, 0, 2, 0, 1 }, A7DY[7] = { 8, 8, 8, 4, 4, 2, 2 };

static void png_pass_size(const Png *g, int pass, u32 *pw, u32 *ph)
{
  if (!g->interlace) { *pw = g->w; *ph = g->h; return; }
  *pw = g->w > A7X0[pass] ? (g->w - A7X0[pass] + A7DX[pass] - 1) / A7DX[pass] : 0;
  *ph = g->h > A7Y0[pass] ? (g->h - A7Y0[pass] + A7DY[pass] - 1) / A7DY[pass] : 0;
}

/* The 13 bytes of an IHDR chunk. Fills in the geometry and the number of filtered bytes; 0 if the header is not valid. */
static int png_ihdr(const u8 *h, Png *g)
{
  g->w = be32(h); g->h = be32(h + 4); g->depth = h[8]; g->ctype = h[9]; g->interlace = h[12];
  if (!g->w || !g->h || g->w > 0x7FFFFFFFu || g->h > 0x7FFFFFFFu || h[10] || h[11] || g->interlace > 1) return 0;
  const int dd = g->depth, ct = g->ctype;
  if (!((ct == 0 && (dd == 1 || dd == 2 || dd == 4 || dd == 8 || dd == 16)) || (ct == 3 && (dd == 1 || dd == 2 || dd == 4 || dd == 8))
        || ((ct == 2 || ct == 4 || ct == 6) && (dd == 8 || dd == 16)))) return 0;
  g->chans = ct == 0 || ct == 3 ? 1 : (ct == 2 ? 3 : (ct == 4 ? 2 : 4));
  g->bpp = g->chans * dd >= 8 ? g->chans * dd / 8 : 1;
  u64 tot = 0;
  for (int ps = 0; ps < (g->interlace ? 7 : 1); ps++) {
    u32 pw, ph; png_pass_size(g, ps, &pw, &ph);
    if (!pw || !ph) continue;
    tot += (u64)ph * (1 + ((u64)pw * (u64)g->chans * (u64)dd + 7) / 8);
    if (tot > 0x7FFFFFF0u) return 0;
  }
  g->nfilt = (size_t)tot;
  return 1;
}

/* Walks the chunks of the PNG at d. 0 unless it is a complete, well-formed PNG whose IDAT chunks have correct checksums. */
static int png_parse(const u8 *d, size_t n, Png *g)
{
  static const u8 sig[8] = { 0x89, 'P', 'N', 'G', 13, 10, 26, 10 };
  memset(g, 0, sizeof *g);
  if (n < 8 + 25 + 12 || memcmp(d, sig, 8)) return 0;
  size_t p = 8; int state = 0;                              /* 0 before the IDAT chunks, 1 in them, 2 after */
  g->idat_even = 1;
  u32 last = 0;
  for (;;) {
    if (n - p < 12) return 0;
    const u32 len = be32(d + p); const u8 *t = d + p + 4;
    if (len > 0x7FFFFFFFu || n - p - 12 < len) return 0;
    if (p == 8) {
      if (memcmp(t, "IHDR", 4) || len != 13 || !png_ihdr(d + p + 8, g)) return 0;
    } else if (!memcmp(t, "IDAT", 4)) {
      if (state == 2) return 0;
      if (be32(d + p + 8 + len) != crc32(t, 4 + (size_t)len)) return 0;
      if (state == 0) { g->idat_first = p; g->idat_size = len; state = 1; }
      else if (last != g->idat_size) g->idat_even = 0;        /* a chunk before this one had another size */
      last = len;
      g->zlen += len; g->idat_end = p + 12 + len; g->nidat++;
      if (g->zlen > 0x7FFFFFF0u) return 0;
    } else {
      if (state == 1) state = 2;
      if (!memcmp(t, "IEND", 4)) { if (state != 2 || len) return 0; g->used = p + 12; break; }
    }
    p += 12 + (size_t)len;
  }
  return g->zlen >= 6;
}

/* The scanlines in stream order. */
typedef struct { int pass; u32 y, ph; size_t rb, pos; } PRow;      /* y: row within its pass; rb: bytes after the filter byte; pos: where the row starts */
static int prow_seek(const Png *g, PRow *r)
{
  for (; r->pass < (g->interlace ? 7 : 1); r->pass++) {
    u32 pw, ph; png_pass_size(g, r->pass, &pw, &ph);
    if (pw && ph) { r->y = 0; r->ph = ph; r->rb = (size_t)(((u64)pw * (u64)g->chans * (u64)g->depth + 7) / 8); return 1; }
  }
  return 0;
}
static int prow_first(const Png *g, PRow *r) { memset(r, 0, sizeof *r); return prow_seek(g, r); }
static int prow_next(const Png *g, PRow *r)
{
  r->pos += r->rb + 1;
  if (++r->y < r->ph) return 1;
  r->pass++;
  return prow_seek(g, r);
}

FINL int png_paeth(int a, int b, int c)
{
  const int p = a + b - c, pa = iabs(p - a), pb = iabs(p - b), pc = iabs(p - c);
  return (pa <= pb && pa <= pc) ? a : (pb <= pc ? b : c);
}
FINL int png_fpred(int ft, int a, int b, int c) { return ft == 1 ? a : (ft == 2 ? b : (ft == 3 ? (a + b) >> 1 : (ft == 4 ? png_paeth(a, b, c) : 0))); }

/* One row, filtered bytes to pixel bytes (dir 0) or back (dir 1). Both rows start with the filter byte; up is the pixel row above or NULL. */
static void png_row_filter(u8 *dst, const u8 *src, const u8 *u, const u8 *up, size_t rb, int bpp, int dir)
{
  /* u: the pixel bytes of this row (dst when unfiltering, src when filtering) */
  const int ft = src[0];
  dst[0] = (u8)ft;
  for (size_t x = 1; x <= rb; x++) {
    const int a = x > (size_t)bpp ? u[x - bpp] : 0, b = up ? up[x] : 0, c = (up && x > (size_t)bpp) ? up[x - bpp] : 0;
    const int pr = png_fpred(ft, a, b, c);
    dst[x] = (u8)(dir ? src[x] - pr : src[x] + pr);
  }
}

/* ---------- deflate: tables ---------- */
static const u16 ZLB[29] = { 3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258 };
static const u8 ZLX[29] = { 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0 };
static const u16 ZDB[30] = { 1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577 };
static const u8 ZDX[30] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13 };
static const u8 ZBX[19] = { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 3, 7 };
static const u8 ZCLO[19] = { 16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15 };
static u8 ZLC[259];                         /* match length to length code 0..28 */
static u8 ZSL[288], ZSD[30];                /* code lengths of the fixed trees */
static u8 PEQ[768], PE8[768], PRC[129];     /* pixel model: energy bucket (fine, and in 8 steps), residual size class */
static u16 PLR[16];                         /* pixel model: 2^17 / (i + 16.5), the reciprocals for the linear prediction's step */
static u8 PQT[2048];                        /* pixel model: a signed difference in 13 steps */
static i16 YC_RR[256], YC_BB[256], YC_IB[512];  /* JPEG's colour conversion: what Cr adds to red and Cb to blue; and from blue's addition back to Cb (-1: none gives it) */
static i32 YC_GR[256], YC_GB[256];              /* green: the parts from Cr and Cb, scaled up by 2^16 (the half that rounds is in the second) */

static void png_tables(void)
{
  for (int c = 0; c < 29; c++) for (int l = ZLB[c]; l < ZLB[c] + (1 << ZLX[c]) && l <= 258; l++) ZLC[l] = (u8)c;
  for (int i = 0; i < 288; i++) ZSL[i] = (u8)(i < 144 ? 8 : (i < 256 ? 9 : (i < 280 ? 7 : 8)));
  for (int i = 0; i < 30; i++) ZSD[i] = 5;
  for (int e = 0; e < 768; e++) { const int bl = bitlen((u32)e); PEQ[e] = (u8)(e < 4 ? e : imin(bl * 2 + ((e >> (bl - 2)) & 1), 23)); }
  for (int e = 0; e < 768; e++) PE8[e] = (u8)(PEQ[e] < 4 ? PEQ[e] : imin(4 + (PEQ[e] - 6) / 4, 7));
  for (int i = 0; i < 16; i++) PLR[i] = (u16)((262144 + (2 * i + 33) / 2) / (2 * i + 33));
  for (int v = -1024; v < 1024; v++) { const int m = v < 0 ? -v : v, q = m < 3 ? m : (m < 5 ? 3 : (m < 9 ? 4 : (m < 17 ? 5 : 6))); PQT[v + 1024] = (u8)(v < 0 ? 6 - q : 6 + q); }
  for (int a = 0; a <= 128; a++) { const int e = bitlen((u32)a); PRC[a] = (u8)(a < 4 ? a : (e <= 6 ? 4 + 2 * (e - 3) + ((a >> (e - 2)) & 1) : 5 + e)); }
  for (int i = 0; i < 256; i++) {                 /* libjpeg's tables: 1.402, 1.772, 0.71414 and 0.34414 as 16-bit fractions */
    const int x = i - 128;
    YC_RR[i] = (i16)((91881 * x + 32768) >> 16); YC_BB[i] = (i16)((116130 * x + 32768) >> 16);
    YC_GR[i] = -46802 * x; YC_GB[i] = -22554 * x + 32768;
  }
  for (int i = 0; i < 512; i++) YC_IB[i] = -1;
  for (int i = 0; i < 256; i++) YC_IB[YC_BB[i] + 256] = (i16)i;
}
FINL int zdcode(u32 dist) { const u32 d = dist - 1; if (d < 4) return (int)d; const int b = bitlen(d) - 1; return 2 * b + (int)((d >> (b - 1)) & 1); }

/* ---------- deflate: the token list ----------
   One byte for a literal (0), three for a match: length - 2 (255 stands for 257 and 258), then distance - 1 in 15 bits
   with the top bit telling 258 from 257. A token never takes more bytes than the data it covers. */
FINL size_t tok_put(u8 *t, u32 len, u32 dist)
{
  if (!len) { t[0] = 0; return 1; }
  const u32 v = (dist - 1) | (len == 258 ? 0x8000u : 0);
  t[0] = (u8)(len >= 257 ? 255 : len - 2); t[1] = (u8)v; t[2] = (u8)(v >> 8);
  return 3;
}
FINL size_t tok_get(const u8 *t, u32 *len, u32 *dist)
{
  if (!t[0]) { *len = 0; *dist = 0; return 1; }
  const u32 v = (u32)t[1] | ((u32)t[2] << 8);
  *len = t[0] == 255 ? 257 + (v >> 15) : (u32)t[0] + 2;
  *dist = (v & 0x7FFF) + 1;
  return 3;
}

enum { ZK_STORED = 0, ZK_FIXED = 1, ZK_DYN = 2, ZK_RAW = 3, ZK_AUTO = 4 };   /* how a block is written: stored, fixed codes, zlib's own codes, codes read from kept header bits, zlib's choice of fixed or own */
typedef struct {
  u32 start, len;               /* the filtered bytes it covers */
  u32 ntok; size_t toff;        /* its tokens: how many, where they start in the token list */
  u8 type, kind, padv, autok;   /* type as found in the stream; kind as it will be written; padv: the bits skipped before a stored block's length; autok: what ZK_AUTO would pick */
  u8 piece;                     /* miniz streams: the compressor began a new piece of input with this block (see zemu) */
  size_t sbit, hbit; u32 hlen;  /* packing: where the block starts in the stream, in bits; dynamic block: where its code-length header sits, and how long it is */
  const u8 *hraw;               /* ZK_RAW: those header bits, packed */
} ZBlk;

/* ---------- inflate that records the stream's tokens and blocks ---------- */
typedef struct {
  u8 *F; size_t n;                                           /* the filtered bytes, with ZPAD spare bytes after them */
  u8 *tok; size_t tlen; u32 ntok;                            /* every token; the bytes of a stored block count as literals */
  ZBlk *b; size_t nb, capb;
  size_t nmatch; int alld1, nstored;                         /* matches in all; whether every distance is 1; stored blocks */
  int endpad; u8 zhdr[2];
} ZParse;
static void zparse_free(ZParse *ps) { free(ps->F); free(ps->tok); free(ps->b); memset(ps, 0, sizeof *ps); }

typedef struct { const u8 *p; size_t n, pos; u64 bits; int cnt; } ZR;
FINL void zr_fill(ZR *z) { while (z->cnt <= 56 && z->pos < z->n) { z->bits |= (u64)z->p[z->pos++] << z->cnt; z->cnt += 8; } }
FINL int zr_get(ZR *z, int k, u32 *v)
{
  if (z->cnt < k) { zr_fill(z); if (z->cnt < k) return 0; }
  *v = (u32)(z->bits & (((u64)1 << k) - 1)); z->bits >>= k; z->cnt -= k;
  return 1;
}
FINL size_t zr_bitpos(const ZR *z) { return z->pos * 8 - (size_t)z->cnt; }

#define ZFB 10
typedef struct { u16 fast[1 << ZFB]; u16 count[16], symbol[288]; } ZHuff;
static int zhuff_build(ZHuff *h, const u8 *len, int n)
{
  u16 offs[16]; int left = 1;
  memset(h->count, 0, sizeof h->count); memset(h->fast, 0, sizeof h->fast);
  for (int i = 0; i < n; i++) h->count[len[i]]++;
  h->count[0] = 0;
  for (int l = 1; l < 16; l++) { left <<= 1; left -= h->count[l]; if (left < 0) return 0; }      /* more codes than fit */
  offs[1] = 0;
  for (int l = 1; l < 15; l++) offs[l + 1] = (u16)(offs[l] + h->count[l]);
  for (int i = 0; i < n; i++) if (len[i]) h->symbol[offs[len[i]]++] = (u16)i;
  u32 code = 0; int idx = 0;
  for (int l = 1; l <= ZFB; l++) {
    for (int k = 0; k < h->count[l]; k++, code++, idx++) {
      u32 r = 0;
      for (int b2 = 0; b2 < l; b2++) r |= ((code >> b2) & 1) << (l - 1 - b2);
      for (u32 x = r; x < (1u << ZFB); x += 1u << l) h->fast[x] = (u16)((l << 9) | h->symbol[idx]);
    }
    code <<= 1;
  }
  return 1;
}
FINL int zhuff_dec(ZR *z, const ZHuff *h)
{
  if (z->cnt < 15) zr_fill(z);
  const u16 e = h->fast[z->bits & ((1u << ZFB) - 1)];
  if (e) { const int l = e >> 9; if (l > z->cnt) return -1; z->bits >>= l; z->cnt -= l; return e & 511; }
  int code = 0, first = 0, index = 0;
  for (int l = 1; l <= 15; l++) {
    if (z->cnt < 1) return -1;
    code |= (int)(z->bits & 1); z->bits >>= 1; z->cnt--;
    const int c = h->count[l];
    if (code - c < first) return h->symbol[index + (code - first)];
    index += c; first += c; first <<= 1; code <<= 1;
  }
  return -1;
}

/* Reads the code lengths of a dynamic block: ll gets nl literal/length lengths, then nd distance lengths. 0 if the header is not valid. */
static int zdyn_header(ZR *z, u8 *ll, int *nl, int *nd)
{
  u32 v; u8 cl[19]; ZHuff h;
  if (!zr_get(z, 5, &v)) return 0;
  *nl = (int)v + 257;
  if (!zr_get(z, 5, &v)) return 0;
  *nd = (int)v + 1;
  if (!zr_get(z, 4, &v)) return 0;
  const int nc = (int)v + 4;
  if (*nl > 286 || *nd > 30) return 0;
  memset(cl, 0, sizeof cl);
  for (int i = 0; i < nc; i++) { if (!zr_get(z, 3, &v)) return 0; cl[ZCLO[i]] = (u8)v; }
  if (!zhuff_build(&h, cl, 19)) return 0;
  int i = 0;
  while (i < *nl + *nd) {
    const int s = zhuff_dec(z, &h);
    if (s < 0) return 0;
    if (s < 16) ll[i++] = (u8)s;
    else {
      int rep, val = 0;
      if (s == 16) { if (!i || !zr_get(z, 2, &v)) return 0; val = ll[i - 1]; rep = 3 + (int)v; }
      else if (s == 17) { if (!zr_get(z, 3, &v)) return 0; rep = 3 + (int)v; }
      else { if (!zr_get(z, 7, &v)) return 0; rep = 11 + (int)v; }
      if (i + rep > *nl + *nd) return 0;
      while (rep--) ll[i++] = (u8)val;
    }
  }
  return ll[256] != 0;
}

static u32 adler32(const u8 *p, size_t n)
{
  u32 a = 1, b = 0;
  while (n) {
    size_t k = n < 5552 ? n : 5552;
    n -= k;
    while (k--) { a += *p++; b += a; }
    a %= 65521; b %= 65521;
  }
  return (b << 16) | a;
}

/* Inflates the zlib stream zd into exactly expect bytes. 0 if it is not a complete, valid stream of that size. */
static int inflate_parse(const u8 *zd, size_t zn, size_t expect, ZParse *ps)
{
  ZR z; memset(&z, 0, sizeof z); z.p = zd; z.n = zn;
  u32 v; ZHuff *hl = (ZHuff *)malloc(sizeof(ZHuff)), *hd = (ZHuff *)malloc(sizeof(ZHuff)); u8 ll[320];
  int ok = 0;
  memset(ps, 0, sizeof *ps);
  ps->F = (u8 *)malloc(expect + ZPAD); ps->tok = (u8 *)malloc(expect + 8); ps->n = expect; ps->alld1 = 1;
  if (!hl || !hd || !ps->F || !ps->tok || zn < 6) goto done;
  if ((zd[0] & 15) != 8 || (zd[0] >> 4) > 7 || ((zd[0] << 8) | zd[1]) % 31 || (zd[1] & 32)) goto done;        /* zlib header: deflate, window up to 32K, no preset dictionary */
  ps->zhdr[0] = zd[0]; ps->zhdr[1] = zd[1];
  z.pos = 2;
  u8 *F = ps->F, *tp = ps->tok;
  size_t pos = 0;
  for (;;) {
    if (ps->nb == ps->capb) {
      const size_t nc = ps->capb ? ps->capb * 2 : 64;
      ZBlk *nbk = (ZBlk *)realloc(ps->b, nc * sizeof(ZBlk));
      if (!nbk) goto done;
      ps->b = nbk; ps->capb = nc;
    }
    ZBlk *b = &ps->b[ps->nb++]; memset(b, 0, sizeof *b);
    u32 fin, ntok = 0;
    b->start = (u32)pos; b->toff = (size_t)(tp - ps->tok); b->sbit = zr_bitpos(&z);
    if (!zr_get(&z, 1, &fin) || !zr_get(&z, 2, &v)) goto done;
    b->type = (u8)v;
    if (b->type == 0) {
      const int padn = z.cnt & 7;
      if (!zr_get(&z, padn, &v)) goto done;
      b->padv = (u8)v;
      u32 len, nlen;
      if (!zr_get(&z, 16, &len) || !zr_get(&z, 16, &nlen) || (len ^ nlen) != 0xFFFF || len > expect - pos) goto done;
      for (u32 i = 0; i < len; i++) { if (!zr_get(&z, 8, &v)) goto done; F[pos++] = (u8)v; *tp++ = 0; }
      ntok = len; ps->nstored++;
    } else if (b->type == 3) goto done;
    else {
      int nl = 288, nd = 30;
      if (b->type == 1) { memcpy(ll, ZSL, 288); memcpy(ll + 288, ZSD, 30); }
      else {
        b->hbit = zr_bitpos(&z);
        if (!zdyn_header(&z, ll, &nl, &nd)) goto done;
        b->hlen = (u32)(zr_bitpos(&z) - b->hbit);
      }
      if (!zhuff_build(hl, ll, nl) || !zhuff_build(hd, ll + nl, nd)) goto done;
      for (;;) {
        const int s = zhuff_dec(&z, hl);
        if (s < 0) goto done;
        if (s < 256) { if (pos >= expect) goto done; F[pos++] = (u8)s; *tp++ = 0; ntok++; continue; }
        if (s == 256) break;
        if (s > 285) goto done;
        u32 len = ZLB[s - 257], dist;
        if (ZLX[s - 257]) { if (!zr_get(&z, ZLX[s - 257], &v)) goto done; len += v; }
        const int ds = zhuff_dec(&z, hd);
        if (ds < 0 || ds > 29) goto done;
        dist = ZDB[ds];
        if (ZDX[ds]) { if (!zr_get(&z, ZDX[ds], &v)) goto done; dist += v; }
        if (dist > pos || len > expect - pos || len > 258) goto done;
        tp += tok_put(tp, len, dist); ntok++; ps->nmatch++;
        if (dist != 1) ps->alld1 = 0;
        if (dist >= 8 && len >= 8) { size_t i = 0; for (; i + 8 <= len; i += 8) memcpy(F + pos + i, F + pos + i - dist, 8); for (; i < len; i++) F[pos + i] = F[pos + i - dist]; pos += len; }
        else for (u32 i = 0; i < len; i++, pos++) F[pos] = F[pos - dist];
      }
    }
    b->len = (u32)pos - b->start; b->ntok = ntok; ps->ntok += ntok;
    if (fin) break;
  }
  if (pos != expect) goto done;
  ps->tlen = (size_t)(tp - ps->tok);
  /* miniz hands its output over in a 32 KB buffer (as used through Rust's flate2); a block that does not fit makes it return
     to its caller, and on coming back it tops up its input to a full piece: note the blocks that follow such a block */
  for (size_t i = 1; i < ps->nb; i++) ps->b[i].piece = (ps->b[i].sbit >> 3) - (ps->b[i - 1].sbit >> 3) > 32768;
  {
    const int padn = z.cnt & 7;
    if (!zr_get(&z, padn, &v)) goto done;
    ps->endpad = (int)v;
    u32 ad = 0;
    for (int i = 0; i < 4; i++) { if (!zr_get(&z, 8, &v)) goto done; ad = (ad << 8) | v; }
    if (zr_bitpos(&z) != zn * 8 || ad != adler32(F, expect)) goto done;          /* nothing may follow the stream */
  }
  memset(F + expect, 0, ZPAD);
  ok = 1;
done:
  free(hl); free(hd);
  if (!ok) zparse_free(ps);
  return ok;
}

/* ---------- deflate: writing a block the way zlib writes it ---------- */
typedef struct { Buf *o; u64 acc; int cnt; } BW;
FINL void bw_put(BW *w, u32 v, int n)             /* n bits, lowest first; n <= 16 */
{
  w->acc |= (u64)v << w->cnt; w->cnt += n;
  if (w->cnt >= 32) {
    Buf *o = w->o;
    if (o->n + 4 <= o->cap || buf_grow(o, 4)) { wr_u32(o->d + o->n, (u32)w->acc); o->n += 4; }
    w->acc >>= 32; w->cnt -= 32;
  }
}
static void bw_pad(BW *w, u32 padv)               /* up to the next byte boundary, filling with these bits; then write the whole bytes out */
{
  const int k = (8 - (w->cnt & 7)) & 7;
  if (k) bw_put(w, padv & ((1u << k) - 1), k);
  while (w->cnt >= 8) { buf_put(w->o, (u8)w->acc); w->acc >>= 8; w->cnt -= 8; }
}

/* zlib's Huffman tree builder (trees.c: build_tree and gen_bitlen), kept step for step: which of two equally rare
   symbols ends up with the shorter code depends on the order in which its heap happens to visit them. */
typedef struct { u32 opt, stat; int heap[573]; u8 depth[573]; u16 dad[573]; u16 blc[16]; } ZTW;
#define ZSM(a, b) (freq[a] < freq[b] || (freq[a] == freq[b] && w->depth[a] <= w->depth[b]))
static void zheap_down(ZTW *w, const u32 *freq, int k, int hl)
{
  const int v = w->heap[k]; int j = k << 1;
  while (j <= hl) {
    if (j < hl && ZSM(w->heap[j + 1], w->heap[j])) j++;
    if (ZSM(v, w->heap[j])) break;
    w->heap[k] = w->heap[j]; k = j; j <<= 1;
  }
  w->heap[k] = v;
}
/* freq and len have room for 2 * elems + 1 entries. Returns the largest symbol in use; adds the coded size to w->opt
   and the size with the fixed codes (slen, if there are any) to w->stat. */
static int ztree_build(ZTW *w, u32 *freq, u16 *len, int elems, const u8 *slen, const u8 *extra, int base, int maxlen)
{
  int hl = 0, hmax = 573, max_code = -1, node, n, m, h, bits;
  for (n = 0; n < elems; n++) { if (freq[n]) { w->heap[++hl] = max_code = n; w->depth[n] = 0; } else len[n] = 0; }
  while (hl < 2) {                                 /* at least two codes, even if unused */
    node = w->heap[++hl] = (max_code < 2 ? ++max_code : 0);
    freq[node] = 1; w->depth[node] = 0; w->opt--;
    if (slen) w->stat -= slen[node];
  }
  for (n = hl / 2; n >= 1; n--) zheap_down(w, freq, n, hl);
  node = elems;
  do {
    n = w->heap[1]; w->heap[1] = w->heap[hl--]; zheap_down(w, freq, 1, hl);
    m = w->heap[1];
    w->heap[--hmax] = n; w->heap[--hmax] = m;
    freq[node] = freq[n] + freq[m];
    w->depth[node] = (u8)((w->depth[n] >= w->depth[m] ? w->depth[n] : w->depth[m]) + 1);
    w->dad[n] = w->dad[m] = (u16)node;
    w->heap[1] = node++;
    zheap_down(w, freq, 1, hl);
  } while (hl >= 2);
  w->heap[--hmax] = w->heap[1];
  for (bits = 0; bits <= 15; bits++) w->blc[bits] = 0;
  len[w->heap[hmax]] = 0;
  int overflow = 0;
  for (h = hmax + 1; h < 573; h++) {
    n = w->heap[h];
    bits = len[w->dad[n]] + 1;
    if (bits > maxlen) { bits = maxlen; overflow++; }
    len[n] = (u16)bits;
    if (n > max_code) continue;                    /* not a leaf */
    w->blc[bits]++;
    const int xbits = n >= base ? extra[n - base] : 0;
    w->opt += freq[n] * (u32)(bits + xbits);
    if (slen) w->stat += freq[n] * (u32)(slen[n] + xbits);
  }
  if (overflow) {
    do {
      bits = maxlen - 1;
      while (w->blc[bits] == 0) bits--;
      w->blc[bits]--; w->blc[bits + 1] += 2; w->blc[maxlen]--;
      overflow -= 2;
    } while (overflow > 0);
    h = 573;
    for (bits = maxlen; bits != 0; bits--) {
      n = w->blc[bits];
      while (n != 0) {
        m = w->heap[--h];
        if (m > max_code) continue;
        if (len[m] != (u16)bits) { w->opt += ((u32)bits - len[m]) * freq[m]; len[m] = (u16)bits; }
        n--;
      }
    }
  }
  return max_code;
}

static void zcodes(const u16 *len, int n, u16 *code)      /* the codes that go with a set of lengths, already bit-reversed for writing */
{
  u16 cnt[16], next[16]; u32 c = 0;
  memset(cnt, 0, sizeof cnt);
  for (int i = 0; i < n; i++) if (len[i] && len[i] <= 15) cnt[len[i]]++;
  next[0] = 0;
  for (int b = 1; b <= 15; b++) { c = (c + cnt[b - 1]) << 1; next[b] = (u16)c; }
  for (int i = 0; i < n; i++) {
    const int l = len[i];
    u32 r = 0;
    if (l && l <= 15) { u32 v = next[l]++; for (int b = 0; b < l; b++) { r = (r << 1) | (v & 1); v >>= 1; } }
    code[i] = (u16)r;
  }
}

/* The code lengths of a tree, run-length coded as deflate prescribes (trees.c: scan_tree and send_tree).
   With blf it counts the symbols of that coding; without, it writes them. */
static void ztree_rle(u16 *len, int max_code, u32 *blf, BW *bw, const u16 *bcode, const u16 *blen)
{
  int prevlen = -1, curlen, nextlen = len[0], count = 0, max_count = 7, min_count = 4;
  if (nextlen == 0) { max_count = 138; min_count = 3; }
  len[max_code + 1] = 0xFFFF;                      /* guard */
  for (int n = 0; n <= max_code; n++) {
    curlen = nextlen; nextlen = len[n + 1];
    if (++count < max_count && curlen == nextlen) continue;
    if (blf) {
      if (count < min_count) blf[curlen] += (u32)count;
      else if (curlen != 0) { if (curlen != prevlen) blf[curlen]++; blf[16]++; }
      else if (count <= 10) blf[17]++;
      else blf[18]++;
    } else {
      if (count < min_count) { do bw_put(bw, bcode[curlen], blen[curlen]); while (--count != 0); }
      else if (curlen != 0) {
        if (curlen != prevlen) { bw_put(bw, bcode[curlen], blen[curlen]); count--; }
        bw_put(bw, bcode[16], blen[16]); bw_put(bw, (u32)(count - 3), 2);
      } else if (count <= 10) { bw_put(bw, bcode[17], blen[17]); bw_put(bw, (u32)(count - 3), 3); }
      else { bw_put(bw, bcode[18], blen[18]); bw_put(bw, (u32)(count - 11), 7); }
    }
    count = 0; prevlen = curlen;
    if (nextlen == 0) { max_count = 138; min_count = 3; }
    else if (curlen == nextlen) { max_count = 6; min_count = 3; }
    else { max_count = 7; min_count = 4; }
  }
}

typedef struct {                                   /* working space for one block */
  u32 lf[573], df[61], bf[39];                     /* how often each literal/length, distance and code-length symbol occurs */
  u16 ll[573], dl[61], bl[39];                     /* their code lengths */
  u16 lc[288], dc[30], bc[19], el[288], ed[30];    /* codes; the lengths used for writing */
  ZTW w;
} ZBW;

/* From the symbol counts of a block: zlib's code lengths. Returns 1 if zlib would write the block with the fixed codes instead. */
static int zblock_plan(ZBW *k, int *lmax, int *dmax, int *mbi)
{
  ZTW *w = &k->w;
  w->opt = w->stat = 0;
  *lmax = ztree_build(w, k->lf, k->ll, 286, ZSL, ZLX, 257, 15);
  *dmax = ztree_build(w, k->df, k->dl, 30, ZSD, ZDX, 0, 15);
  memset(k->bf, 0, 19 * sizeof(u32));
  ztree_rle(k->ll, *lmax, k->bf, NULL, NULL, NULL);
  ztree_rle(k->dl, *dmax, k->bf, NULL, NULL, NULL);
  ztree_build(w, k->bf, k->bl, 19, NULL, ZBX, 0, 7);
  int m;
  for (m = 18; m >= 3; m--) if (k->bl[ZCLO[m]]) break;
  *mbi = m;
  w->opt += 3 * ((u32)m + 1) + 14;
  return ((w->stat + 10) >> 3) <= ((w->opt + 10) >> 3);
}
static void zblock_trees(BW *bw, ZBW *k, int lmax, int dmax, int mbi)       /* the header of a dynamic block: the code lengths */
{
  zcodes(k->bl, 19, k->bc);
  bw_put(bw, (u32)(lmax + 1 - 257), 5); bw_put(bw, (u32)dmax, 5); bw_put(bw, (u32)(mbi + 1 - 4), 4);
  for (int r = 0; r <= mbi; r++) bw_put(bw, k->bl[ZCLO[r]], 3);
  ztree_rle(k->ll, lmax, NULL, bw, k->bc, k->bl);
  ztree_rle(k->dl, dmax, NULL, bw, k->bc, k->bl);
}

FINL u32 bits_at(const u8 *p, size_t bit, int n)           /* n <= 16 bits starting at a bit offset; the caller keeps it inside the array */
{
  u32 v = 0;
  for (int i = 0; i < n; i++, bit++) v |= (u32)((p[bit >> 3] >> (bit & 7)) & 1) << i;
  return v;
}

/* Counts what the tokens of a block cover and how often each symbol occurs. 0 if a token does not fit the data. */
static int zblock_count(ZBW *k, const u8 *F, size_t n, size_t *pos, const u8 **tokp, const u8 *tokend, u32 ntok)
{
  const u8 *tp = *tokp; size_t p = *pos;
  memset(k->lf, 0, 286 * sizeof(u32)); memset(k->df, 0, 30 * sizeof(u32));
  for (u32 i = 0; i < ntok; i++) {
    u32 len, dist;
    if (tp >= tokend || (tp[0] && tokend - tp < 3)) return 0;
    tp += tok_get(tp, &len, &dist);
    if (!len) { if (p >= n) return 0; k->lf[F[p++]]++; }
    else { if (len < 3 || len > n - p || dist > p) return 0; k->lf[257 + ZLC[len]]++; k->df[zdcode(dist)]++; p += len; }
  }
  k->lf[256] = 1;
  *pos = p; *tokp = tp;
  return 1;
}

/* Writes one block as its kind says. 0 if that cannot be done. */
static int zblock_write(BW *bw, ZBW *k, const u8 *F, size_t n, size_t *pos, const u8 **tokp, const u8 *tokend, const ZBlk *b, int last)
{
  const u8 *tp = *tokp; size_t p = *pos; const size_t p0 = p;
  if (!zblock_count(k, F, n, &p, &tp, tokend, b->ntok)) return 0;
  if (b->kind == ZK_STORED) {
    const size_t len = p - p0;
    if (len > 65535) return 0;
    bw_put(bw, (u32)last, 3); bw_pad(bw, b->padv);
    buf_put(bw->o, (u8)len); buf_put(bw->o, (u8)(len >> 8)); buf_put(bw->o, (u8)~len); buf_put(bw->o, (u8)(~len >> 8));
    buf_write(bw->o, F + p0, len);
  } else {
    int lmax = 0, dmax = 0, mbi = 0, fixed = b->kind == ZK_FIXED;
    if (b->kind == ZK_DYN || b->kind == ZK_AUTO) { const int f = zblock_plan(k, &lmax, &dmax, &mbi); if (b->kind == ZK_AUTO) fixed = f; }
    memset(k->el, 0, sizeof k->el); memset(k->ed, 0, sizeof k->ed);
    if (fixed) {
      bw_put(bw, (u32)last | 2, 3);
      for (int i = 0; i < 288; i++) k->el[i] = ZSL[i];
      for (int i = 0; i < 30; i++) k->ed[i] = ZSD[i];
    } else if (b->kind == ZK_RAW) {
      ZR zr; u8 ll[320]; int nl, nd;
      memset(&zr, 0, sizeof zr); zr.p = b->hraw; zr.n = ((size_t)b->hlen + 7) / 8;
      if (!b->hraw || !zdyn_header(&zr, ll, &nl, &nd) || zr_bitpos(&zr) != b->hlen) return 0;
      bw_put(bw, (u32)last | 4, 3);
      for (u32 i = 0; i < b->hlen; i += 16) { const int t = b->hlen - i < 16 ? (int)(b->hlen - i) : 16; bw_put(bw, bits_at(b->hraw, i, t), t); }
      for (int i = 0; i < nl; i++) k->el[i] = ll[i];
      for (int i = 0; i < nd; i++) k->ed[i] = ll[nl + i];
    } else {
      bw_put(bw, (u32)last | 4, 3);
      zblock_trees(bw, k, lmax, dmax, mbi);
      for (int i = 0; i <= lmax; i++) k->el[i] = k->ll[i];
      for (int i = 0; i <= dmax; i++) k->ed[i] = k->dl[i];
    }
    zcodes(k->el, 288, k->lc); zcodes(k->ed, 30, k->dc);
    tp = *tokp; p = p0;
    for (u32 i = 0; i < b->ntok; i++) {
      u32 len, dist;
      tp += tok_get(tp, &len, &dist);
      if (!len) { const int s = F[p++]; if (!k->el[s]) return 0; bw_put(bw, k->lc[s], k->el[s]); }
      else {
        const int lc = ZLC[len], s = 257 + lc, dc = zdcode(dist);
        if (!k->el[s] || !k->ed[dc]) return 0;
        bw_put(bw, k->lc[s], k->el[s]);
        if (ZLX[lc]) bw_put(bw, len - ZLB[lc], ZLX[lc]);
        bw_put(bw, k->dc[dc], k->ed[dc]);
        if (ZDX[dc]) bw_put(bw, dist - ZDB[dc], ZDX[dc]);
        p += len;
      }
    }
    if (!k->el[256]) return 0;
    bw_put(bw, k->lc[256], k->el[256]);
  }
  *pos = p; *tokp = tp;
  return !bw->o->fail;
}

/* The whole zlib stream: header, the blocks, padding, checksum. 0 if the tokens and blocks do not describe the data. */
static int zstream_build(Buf *o, const u8 *F, size_t n, const u8 *tok, size_t tlen, const ZBlk *blk, size_t nb, const u8 *zhdr, int endpad)
{
  ZBW *k = (ZBW *)malloc(sizeof(ZBW));
  if (!k) { o->fail = 1; return 0; }
  BW bw; bw.o = o; bw.acc = 0; bw.cnt = 0;
  buf_put(o, zhdr[0]); buf_put(o, zhdr[1]);
  size_t pos = 0; const u8 *tp = tok; int ok = nb > 0;
  for (size_t i = 0; ok && i < nb; i++) ok = zblock_write(&bw, k, F, n, &pos, &tp, tok + tlen, &blk[i], i + 1 == nb);
  if (ok && (pos != n || tp != tok + tlen)) ok = 0;
  if (ok) { bw_pad(&bw, (u32)endpad); buf_be32(o, adler32(F, n)); ok = !o->fail; }
  free(k);
  return ok;
}

/* Packing: decides how each block of the stream will be written. For a dynamic block it checks whether zlib's own code
   lengths are the ones the stream uses; if not, the header bits are kept (in hb). Also notes what zlib would have chosen. */
static int zblocks_classify(ZParse *ps, const u8 *zs, Buf *hb)
{
  ZBW *k = (ZBW *)malloc(sizeof(ZBW));
  Buf t = { 0, 0, 0, 0 };
  if (!k) return 0;
  size_t pos = 0; const u8 *tp = ps->tok; int ok = 1;
  size_t *hoff = (size_t *)malloc((ps->nb + 1) * sizeof(size_t));
  if (!hoff) { free(k); return 0; }
  for (size_t i = 0; ok && i < ps->nb; i++) {
    ZBlk *b = &ps->b[i];
    hoff[i] = (size_t)-1;
    if (!zblock_count(k, ps->F, ps->n, &pos, &tp, ps->tok + ps->tlen, b->ntok)) { ok = 0; break; }
    if (b->type == 0) { b->kind = ZK_STORED; b->autok = 255; continue; }
    int lmax, dmax, mbi;
    const int fixed = zblock_plan(k, &lmax, &dmax, &mbi);
    b->autok = (u8)(fixed ? 1 : 2);
    if (b->type == 1) { b->kind = ZK_FIXED; continue; }
    BW bw; bw.o = &t; bw.acc = 0; bw.cnt = 0; t.n = 0;
    zblock_trees(&bw, k, lmax, dmax, mbi);
    const u32 bits = (u32)(t.n * 8 + (size_t)bw.cnt);
    bw_pad(&bw, 0);
    int same = bits == b->hlen && !t.fail;
    for (u32 j = 0; same && j < b->hlen; j += 16) { const int c = b->hlen - j < 16 ? (int)(b->hlen - j) : 16; same = bits_at(zs, b->hbit + j, c) == bits_at(t.d, j, c); }
    if (same) b->kind = ZK_DYN;
    else {                                         /* keep the header as it is */
      b->kind = ZK_RAW; hoff[i] = hb->n;
      for (u32 j = 0; j < b->hlen; j += 8) { const int c = b->hlen - j < 8 ? (int)(b->hlen - j) : 8; buf_put(hb, (u8)bits_at(zs, b->hbit + j, c)); }
    }
    if (t.fail) ok = 0;
  }
  if (hb->fail) ok = 0;
  for (size_t i = 0; ok && i < ps->nb; i++) if (hoff[i] != (size_t)-1) ps->b[i].hraw = hb->d + hoff[i];
  free(t.d); free(k); free(hoff);
  return ok;
}

/* ---------- deflate: recomputing zlib's choices ----------
   zlib decides, byte position by byte position, between a literal and a match, using a hash table of three-byte strings
   and chains of earlier positions with the same hash (deflate.c: deflate_fast, deflate_slow, deflate_rle, longest_match).
   This follows that code step for step, on absolute positions instead of zlib's sliding window. Details that matter:
   the chain is walked at most `chain` steps and stops at the first match of `nice` bytes; a quarter as long once a
   match of `good` bytes is in hand; levels 4-9 look one position ahead before taking a match (lazy matching);
   the string at the start of the window can never be matched; and near the end of the data the search compares
   bytes past the end, which are zeros at first and, once the window has slid, bytes from one window back. */
typedef struct { u8 func, level, filtered, mem, wbits; } ZCfg;      /* func: by level, one of zlib's two special strategies, or miniz's fastest */
enum { ZF_LEVEL = 0, ZF_HUFF = 1, ZF_RLE = 2, ZF_MINIZ = 3 };
static const u16 ZCONF[10][4] = {                 /* per level: good, lazy, nice, chain */
  { 0, 0, 0, 0 }, { 4, 4, 8, 4 }, { 4, 5, 16, 8 }, { 4, 6, 32, 32 }, { 4, 4, 16, 16 },
  { 8, 16, 32, 32 }, { 8, 16, 128, 128 }, { 8, 32, 128, 256 }, { 32, 128, 258, 1024 }, { 32, 258, 258, 4096 }
};

typedef struct {
  const ZCfg *c; u8 *F; size_t n, stop;           /* stop: packing trial runs end once this many bytes are covered */
  const u8 *atok; const ZBlk *blk; size_t nblk;   /* packing: the stream's tokens and blocks; unpacking: the blocks, if their token counts are known beforehand */
  Buf *cor; size_t maxcor;                        /* packing: where corrections go (or NULL to only count them); give up beyond maxcor */
  const u8 *cin, *cend;                           /* unpacking: the corrections */
  u8 *etok; u32 *bcount;                          /* out, both optional: every token; packing: tokens per block */
  size_t etlen, ncor; u32 ntok; int bad, over;    /* out */
  size_t bi, bend; const u8 *ap; int in_stored, newblock; u32 tblock, lastc, nextc;      /* newblock: a block ended with the token just decided */
} ZRun;

static void zrun_block(ZRun *r)                   /* packing: settle on the block that holds the next byte */
{
  while (r->bi < r->nblk && r->blk[r->bi].len == 0) { if (r->bcount) r->bcount[r->bi] = 0; r->bi++; }
  if (r->bi < r->nblk) { const ZBlk *b = &r->blk[r->bi]; r->bend = (size_t)b->start + b->len; r->in_stored = b->type == 0; r->ap = r->atok + b->toff; }
}
static void zrun_next_cor(ZRun *r)                /* unpacking: read where the next correction applies */
{
  u32 d;
  if (r->cin >= r->cend) { r->nextc = 0xFFFFFFFFu; return; }
  if (!rd_var(&r->cin, r->cend, &d) || d > 0xFFFFFFFEu - r->lastc) { r->bad = 1; r->nextc = 0xFFFFFFFFu; return; }
  r->nextc = r->lastc + d; r->lastc = r->nextc;
}

/* zlib would emit (plen, pdist) at byte q; plen 0 is a literal. Returns what the stream really has there. */
FINL u32 zdecide(ZRun *r, size_t q, u32 plen, u32 pdist, u32 *adist)
{
  u32 alen = plen, ad = pdist;
  if (r->atok) {
    if (r->in_stored) { if (alen > r->bend - q) { alen = 0; ad = 0; } }       /* inside a stored block the stream has no tokens: zlib's own, cut at the block's end */
    else r->ap += tok_get(r->ap, &alen, &ad);
    if (alen != plen || (alen && ad != pdist)) {
      if (r->cor) { u8 t[3]; buf_var(r->cor, r->ntok - r->lastc); r->lastc = r->ntok; buf_write(r->cor, t, tok_put(t, alen, ad)); }
      if (++r->ncor > r->maxcor || r->ncor > 64 + (size_t)r->ntok / 16) r->over = 1;      /* too many: these are not zlib's choices */
    }
  } else if (r->ntok == r->nextc) {
    if (r->cend - r->cin < 1 || (r->cin[0] && r->cend - r->cin < 3)) { r->bad = 1; return 0; }
    r->cin += tok_get(r->cin, &alen, &ad);
    if (alen && (alen < 3 || alen > r->n - q || ad > q)) { r->bad = 1; return 0; }
    zrun_next_cor(r);
  }
  if (r->etok) r->etlen += tok_put(r->etok + r->etlen, alen, ad);
  r->ntok++;
  if (r->atok) {
    if (r->bi < r->nblk && q + (alen ? alen : 1) >= r->bend) {                    /* the block is complete */
      if (r->bcount) r->bcount[r->bi] = r->ntok - r->tblock;
      r->tblock = r->ntok; r->bi++; r->newblock = 1;
      zrun_block(r);
    }
  } else if (r->bi < r->nblk && r->ntok - r->tblock >= r->blk[r->bi].ntok) {
    r->tblock = r->ntok; r->bi++; r->newblock = 1;
    while (r->bi < r->nblk && r->blk[r->bi].ntok == 0) r->bi++;
  }
  *adist = ad;
  return alen;
}

FINL int zcommon(const u8 *a, const u8 *b, int max)        /* bytes the two strings share at their start, at most max; may read 7 bytes beyond max */
{
  int i = 0;
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
  while (i < max) {
    u64 x, y;
    memcpy(&x, a + i, 8); memcpy(&y, b + i, 8);
    if (x != y) { i += ctz64(x ^ y) >> 3; return i < max ? i : max; }
    i += 8;
  }
  return max;
#else
  while (i < max && a[i] == b[i]) i++;
  return i;
#endif
}

/* Runs zlib's choices over the filtered bytes. 0 only if memory ran out; r->bad and r->over report the rest. */
static int zemu(ZRun *r)
{
  const ZCfg *c = r->c; u8 *F = r->F; const size_t n = r->n;
  const u32 w = 1u << c->wbits, wmask = w - 1, maxd = w - 262;
  const int hbits = c->mem + 7, hshift = (hbits + 2) / 3; const u32 hmask = (1u << hbits) - 1;
  const u32 good = ZCONF[c->level][0], lazy = ZCONF[c->level][1], nicec = ZCONF[c->level][2], chainc = ZCONF[c->level][3];
  const int slow = c->level >= 4;
  u32 *head = NULL, *prev = NULL;
  r->etlen = 0; r->ncor = 0; r->ntok = 0; r->bad = 0; r->over = 0; r->bi = 0; r->bend = 0; r->in_stored = 0; r->newblock = 0; r->tblock = 0; r->lastc = 0; r->nextc = 0xFFFFFFFFu;
  if (r->atok) zrun_block(r);
  else { zrun_next_cor(r); while (r->bi < r->nblk && r->blk[r->bi].ntok == 0) r->bi++; }
  memset(F + n, 0, ZPAD);
  if (c->func == ZF_LEVEL) {
    head = (u32 *)calloc((size_t)1 << hbits, sizeof(u32)); prev = (u32 *)calloc(w, sizeof(u32));
    if (!head || !prev) { free(head); free(prev); return 0; }
  }
#define ZHASH(p) ((((u32)F[p] << (2 * hshift)) ^ ((u32)F[(p) + 1] << hshift) ^ F[(p) + 2]) & hmask)
#define ZINSERT(p, hh) do { const u32 h_ = ZHASH(p); (hh) = head[h_]; prev[(p) & wmask] = (hh); head[h_] = (u32)(p); } while (0)
/* zlib's longest_match: the best match for position p_ among the chain starting at cur_, longer than best_ */
#define ZLONGEST(p_, cur_, best_, ms_, out_) do { \
    u32 chain_ = chainc, cur2_ = (cur_); int bl_ = (int)(best_); \
    const u32 la_ = (u32)(n - (p_)), limit_ = (p_) - wbase > maxd ? (u32)(p_) - maxd : wbase; \
    const int nice_ = nicec > la_ ? (int)la_ : (int)nicec; \
    const u8 *sc_ = F + (p_); \
    if ((u32)bl_ >= good) chain_ >>= 2; \
    do { \
      const u8 *m_ = F + cur2_; \
      if (m_[bl_] != sc_[bl_] || m_[bl_ - 1] != sc_[bl_ - 1] || m_[0] != sc_[0] || m_[1] != sc_[1]) continue; \
      const int len_ = 3 + zcommon(sc_ + 3, m_ + 3, 255); \
      if (len_ > bl_) { (ms_) = cur2_; bl_ = len_; if (len_ >= nice_) break; } \
    } while ((cur2_ = prev[cur2_ & wmask]) > limit_ && --chain_ != 0); \
    (out_) = (u32)bl_ <= la_ ? (u32)bl_ : la_; \
  } while (0)
/* at the top of each of zlib's steps: its window moves on when fewer than 262 bytes of lookahead are left */
#define ZWINDOW(p_) do { \
    if (wend - (p_) < 262) { \
      if ((p_) - wbase >= 2 * (size_t)w - 262) { wbase += w; if (!slid) { slid = 1; for (int i_ = 0; i_ < ZPAD; i_++) F[n + (size_t)i_] = F[n + (size_t)i_ - w]; } } \
      wend = n - wbase < 2 * (size_t)w ? n : (size_t)wbase + 2 * (size_t)w; \
    } \
  } while (0)
  u32 wbase = 0; size_t wend = n < 2 * (size_t)w ? n : 2 * (size_t)w; int slid = 0;
  size_t p = 0;
  if (c->func == ZF_HUFF) {
    for (; p < n && p < r->stop && !r->over && !r->bad; ) { u32 ad; const u32 al = zdecide(r, p, 0, 0, &ad); p += al ? al : 1; }
  } else if (c->func == ZF_RLE) {
    while (p < n && p < r->stop && !r->over && !r->bad) {
      u32 L = 0, ad;
      if (n - p >= 3 && p > 0) {
        const u8 pv = F[p - 1];
        if (F[p] == pv && F[p + 1] == pv && F[p + 2] == pv) {
          L = 3;
          while (L < 258 && F[p + L] == pv) L++;
          if (L > n - p) L = (u32)(n - p);
        }
      }
      const u32 al = zdecide(r, p, L, L ? 1 : 0, &ad);
      p += al ? al : 1;
    }
  } else if (c->func == ZF_MINIZ) {
    /* miniz's fastest setting (tdefl_compress_fast; Rust's miniz_oxide has the same code): the data is taken a piece of 4096
       bytes at a time, and a match never runs past the end of its piece. A table of 4096 entries, keyed by a hash of the
       next three bytes, holds the last position where a token began with that hash, as 16 bits. That one place is tried and
       nothing else; a match of three bytes from 8192 bytes back or more is not taken. The last three bytes of a piece are
       literals. A new piece also begins with every block that is marked so (level 1), which is what happens when the
       compressor had to hand over its output after the block before; with level 2 the pieces just follow one another. */
    u16 *ht = (u16 *)calloc(4096, sizeof(u16));
    size_t dsize = 0, pstart = 0; int fresh = 1;   /* dsize: how far back a match may reach */
    if (!ht) return 0;
    while (p < n && p < r->stop && !r->over && !r->bad) {
      if (r->newblock) { r->newblock = 0; if (c->level == 1 && r->bi < r->nblk && r->blk[r->bi].piece) { pstart = p; fresh = 1; } }
      while (p - pstart >= 4096) { pstart += 4096; fresh = 1; }
      const size_t pe = n - pstart < 4096 ? n : pstart + 4096, la = pe - p;
      u32 L = 0, dist = 0, ad;
      if (fresh) { fresh = 0; if (dsize > 32768 - (pe - pstart)) dsize = 32768 - (pe - pstart); }
      if (la >= 4) {
        const u32 t = (u32)F[p] | ((u32)F[p + 1] << 8) | ((u32)F[p + 2] << 16), h = (t ^ (t >> 17)) & 4095;
        const u32 probe = ht[h];
        ht[h] = (u16)p;
        dist = (u16)((u32)p - probe);
        if (dist && dist <= dsize) {
          const u8 *q = F + p - dist;
          if (q[0] == F[p] && q[1] == F[p + 1] && q[2] == F[p + 2]) {
            L = 3 + (u32)zcommon(F + p + 3, q + 3, 255);
            if (L == 3 && dist >= 8192) L = 0;
            else if (L > la) L = (u32)la;
          }
        }
      }
      const u32 al = zdecide(r, p, L, L ? dist : 0, &ad);
      const size_t step = al ? al : 1;
      p += step; dsize = dsize + step > 32768 ? 32768 : dsize + step;
    }
    free(ht);
  } else if (!slow) {
    while (p < n && p < r->stop && !r->over && !r->bad) {
      u32 hh = 0, L = 2, ms = 0, ad;
      ZWINDOW(p);
      if (n - p >= 3) ZINSERT(p, hh);
      if (hh > wbase && p - hh <= maxd) ZLONGEST(p, hh, 2, ms, L);
      const u32 pl = L >= 3 ? L : 0;
      const u32 al = zdecide(r, p, pl, pl ? (u32)p - ms : 0, &ad);
      if (al) {
        if (al <= lazy && n - p - al >= 3) for (size_t i = p + 1; i < p + al; i++) { u32 t; ZINSERT(i, t); (void)t; }
        p += al;
      } else p++;
    }
  } else {
    int ma = 0; u32 ml = 2, ms = 0;                /* zlib's match_available, match_length, match_start */
    while (p < n && !r->over && !r->bad) {
      u32 hh = 0, ad;
      ZWINDOW(p);
      if (n - p >= 3) ZINSERT(p, hh);
      const u32 pl = ml, pm = ms;                  /* the match found one position back */
      ml = 2;
      if (hh > wbase && pl < lazy && p - hh <= maxd) {
        ZLONGEST(p, hh, pl, ms, ml);
        if (ml <= 5 && (c->filtered || (ml == 3 && p - ms > 4096))) ml = 2;
      }
      const int pmatch = pl >= 3 && ml <= pl;      /* the earlier match stands: zlib emits it */
      if (!pmatch && !ma) { ma = 1; p++; continue; }
      const size_t q = p - 1;
      if (q >= r->stop) break;
      const u32 al = zdecide(r, q, pmatch ? pl : 0, pmatch ? (u32)(q - pm) : 0, &ad);
      if (r->bad) break;
      if (al) {
        for (size_t i = p + 1; i < q + al; i++) if (n - i >= 3) { u32 t; ZINSERT(i, t); (void)t; }
        ma = 0; ml = 2; p = q + al;
      } else {
        if (pmatch) {                              /* zlib would have taken the match but the stream has a literal: look again from here */
          ml = 2;
          if (hh > wbase && 2 < lazy && p - hh <= maxd) {
            ZLONGEST(p, hh, 2, ms, ml);
            if (ml <= 5 && (c->filtered || (ml == 3 && p - ms > 4096))) ml = 2;
          }
        }
        ma = 1; p++;
      }
    }
    if (ma && p >= n && !r->over && !r->bad) { u32 ad; if (zdecide(r, n - 1, 0, 0, &ad)) r->bad = 1; }      /* the literal still waiting at the end */
  }
#undef ZHASH
#undef ZINSERT
#undef ZLONGEST
#undef ZWINDOW
  free(head); free(prev);
  if (!r->atok && !r->bad && (r->nextc != 0xFFFFFFFFu || r->cin != r->cend)) r->bad = 1;       /* corrections left over */
  return 1;
}

static void zcfg_set(ZCfg *c, int func, int level, int filtered, int mem, int wbits)
{
  c->func = (u8)func; c->level = (u8)level; c->filtered = (u8)filtered; c->mem = (u8)mem; c->wbits = (u8)wbits;
}
static int zcfg_valid(const ZCfg *c)
{
  return c->func <= ZF_MINIZ && (c->func != ZF_MINIZ || c->level <= 2) && c->level >= 1 && c->level <= 9 && c->filtered <= 1 && c->mem >= 1 && c->mem <= 9 && c->wbits >= 9 && c->wbits <= 15;
}

/* Packing: finds the zlib settings whose choices agree best with the stream, by trying each on the start of the data.
   Returns the number of disagreements of the best one there. */
static size_t zcfg_find(ZParse *ps, ZCfg *best)
{
  int mems[9], nmem = 0, wbs[2], nwb = 0, lv[9];
  const int w0 = (ps->zhdr[0] >> 4) + 8 < 9 ? 9 : (ps->zhdr[0] >> 4) + 8, flevel = ps->zhdr[1] >> 6;
  for (size_t i = 0; i + 1 < ps->nb && !nmem; i++) {       /* zlib closes a block when its symbol buffer is full: a power of two minus one */
    const u32 t0 = ps->b[i].ntok + 1;
    if (ps->b[i].type && t0 >= 128 && t0 <= 32768 && !(t0 & (t0 - 1))) mems[nmem++] = bitlen(t0) - 7;
  }
  if (!nmem) { static const u8 all[9] = { 8, 9, 7, 6, 5, 4, 3, 2, 1 }; for (int i = 0; i < 9; i++) mems[nmem++] = all[i]; }   /* no full block to tell from */
  wbs[nwb++] = w0;
  if (w0 != 15) wbs[nwb++] = 15;                           /* a writer may have shrunk the header's window after the fact */
  {                                                        /* levels in the order the header's hint suggests */
    static const u8 ord[4][9] = { { 1, 2, 3, 4, 5, 6, 7, 8, 9 }, { 5, 4, 3, 2, 6, 1, 7, 8, 9 }, { 6, 5, 7, 4, 8, 9, 3, 2, 1 }, { 9, 7, 8, 6, 5, 4, 3, 2, 1 } };
    for (int i = 0; i < 9; i++) lv[i] = ord[flevel][i];
  }
  ZRun r; ZCfg c;
  size_t bestn = (size_t)-1;
  const size_t stop = ps->n < ((size_t)1 << 17) ? ps->n : ((size_t)1 << 17);
  zcfg_set(best, ZF_LEVEL, 6, 0, mems[0], wbs[0]);
  for (int pass = 0; pass < 4 && bestn; pass++) {          /* 0: no matches at all, 1: runs only, 2: zlib's nine levels, 3: miniz's fastest */
    if (pass == 0 && ps->nmatch) continue;
    if (pass == 1 && (!ps->nmatch || !ps->alld1)) continue;
    for (int mi = 0; mi < nmem && bestn; mi++) for (int wi = 0; wi < (pass == 2 ? nwb : 1) && bestn; wi++)
      for (int li = 0; li < (pass == 2 ? 9 : (pass == 3 ? 2 : 1)) && bestn; li++) for (int fl = 0; fl < (pass == 2 && lv[li] >= 4 ? 2 : 1) && bestn; fl++) {
        if (pass == 3 && (mi || wi)) continue;
        zcfg_set(&c, pass == 0 ? ZF_HUFF : (pass == 1 ? ZF_RLE : (pass == 2 ? ZF_LEVEL : ZF_MINIZ)), pass == 2 ? lv[li] : (pass == 3 ? li + 1 : 1), pass == 2 ? !fl : 0, pass == 3 ? 8 : mems[mi], pass == 3 ? 15 : wbs[wi]);
        memset(&r, 0, sizeof r);
        r.c = &c; r.F = ps->F; r.n = ps->n; r.stop = stop; r.atok = ps->tok; r.blk = ps->b; r.nblk = ps->nb;
        r.maxcor = bestn == (size_t)-1 ? ps->n : bestn - 1;
        if (!zemu(&r)) return (size_t)-1;
        if (!r.over && r.ncor < bestn) { bestn = r.ncor; *best = c; }
      }
  }
  return bestn;
}

/* ---------- PNG: the pixel model ----------
   Every byte of a pixel is predicted from the bytes already known around it: the one to the left (a), above (b),
   above-left (c), and the same byte's neighbours in the row above. The prediction is the median of a, b and a + b - c
   (as in JPEG-LS); for the second and later bytes of a pixel, the amount by which the byte before it missed its own
   prediction is added, because colour channels move together. What is coded is how far the byte lies from the
   prediction: a size class (one of 14, a 16-way symbol from the average of two context tables), then the bits inside
   the class, then the sign. One of the two tables, and the sign, go by where a second, adaptive prediction lies
   relative to the first (see plin_prep). Palette images and bit depths below 8 are coded directly, half a byte at a
   time, in the context of the bytes to the left and above. The filter byte in front of each row is a symbol of its own.
   The tables and the coder are the ones the fast JPEG level uses. */
typedef signed char i8;
enum {                                  /* tables */
  PG_T1 = 0,                            /* size class: byte of the pixel, where the linear prediction lies, energy around, class of the byte before it in the pixel */
  PG_T2 = PG_T1 + 8 * 13 * 8 * 4,       /* size class: byte of the pixel, class to the left, class above, class of the byte before it */
  PG_TF = PG_T2 + 8 * 16 * 16 * 4,      /* filter type: the filter of the row above */
  PG_DA = PG_TF + 8,                    /* mode B, distance: one of eight likely ones, or another */
  PG_DB = PG_DA + 4,                    /* mode B, another distance: its bit length */
  PG_LEN = PG_DB + 1,                   /* mode B, match length class: by the kind of distance */
  PG_CI = PG_LEN + 9,                   /* mode C, which of the places found: by how many were found and where the two token-start places stand */
  PG_CD = PG_CI + 36,                   /* mode C, a distance that was not found: its bit length */
  PG_CS = PG_CD + 1,                    /* mode C, how much shorter than possible the match is */
  PG_PA = PG_CS + 1,                    /* drawings, kind of token: which neighbours are equal to each other, how far apart left and above are, the kind before */
  PG_PB = PG_PA + 384,                  /* drawings, kind of token: the kind above, the kind to the left */
  PG_LDY = PG_PB + 256,                 /* drawings, a match's distance: rows up (bit length) */
  PG_LDX = PG_LDY + 1,                  /* drawings, a match's distance: columns across (bit length), by rows up */
  PG_LLN = PG_LDX + 4,                  /* drawings, a match's length (bit length): repeated distance or new one */
  PG_NCDF = PG_LLN + 2,
  PG_TH = PG_NCDF,                      /* palette and low bit depths: the high and the low half of a byte; drawings: a place in the colour cache */
  PG_TLO = PG_TH + 4096,
  PG_NCDF_DIRECT = PG_TLO + 65536
};
enum {                                  /* single-bit slots */
  PG_X = 0,                             /* bits inside a size class: byte of the pixel, class */
  PG_S = PG_X + 8 * 16 * 40,            /* sign: byte of the pixel, signs of the misses before it, to the left and above, class */
  PG_FL = PG_S + 8 * 9 * 16 * 3,        /* mode B: literal or match, by the literals since the last match */
  PG_LX = PG_FL + 16,                   /* mode B: bits inside a length class */
  PG_CF = PG_LX + 16 * 40,              /* mode C: literal or match, by the longest match found here, whether the next byte has a longer one, the token before, whether a token began with these bytes */
  PG_CE = PG_CF + 128,                  /* mode C: whether the match is as long as it can be, by that length */
  PG_CX = PG_CE + 8,                    /* mode C: bits inside a shortfall class */
  PG_FB = PG_CX + 16 * 40,              /* drawings: bits of a match's rows up, columns across, length (two kinds); the sign of the columns */
  PG_NBITS = PG_FB + 4 * 16 * 40 + 4
};
static const u8 PCB[16] = { 0, 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 128, 0, 0 };          /* first value of each size class */
static const u8 PCN[16] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 6, 0, 0, 0 };                  /* bits inside it (a miss of 128 is a class of its own) */
static const u8 PLN[16] = { 0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 6, 7, 0, 0 };                  /* the same for match lengths, which go up to 255 + 3 */
static const u16 CI_FLAT[16] = { 2047, 4094, 6141, 8188, 10235, 12282, 14329, 16376, 18423, 20470, 22517, 24564, 26611, 28658, 30705, 0x8000 };

static int pcoder_init(Coder *z, int enc, const u8 *in, size_t il, int direct)
{
  const int nc = direct ? PG_NCDF_DIRECT : PG_NCDF;
  memset(z, 0, sizeof *z);
  z->enc = enc; z->in = in; z->il = il;
  z->cd = (Cdf *)malloc(sizeof(Cdf) * (size_t)nc); z->bs = (u32 *)malloc(sizeof(u32) * PG_NBITS);
  if (enc) z->rec = (u32 *)malloc(sizeof(u32) * REC_CAP);
  if (!z->cd || !z->bs || (enc && !z->rec)) return 0;
  for (int k = 0; k < PG_TF; k++) memcpy(z->cd[k].c, CI_SIZE, sizeof(Cdf));
  for (int k = PG_TF; k < PG_DA; k++) memcpy(z->cd[k].c, CI_8, sizeof(Cdf));
  for (int k = PG_DA; k < PG_LEN; k++) memcpy(z->cd[k].c, CI_FLAT, sizeof(Cdf));
  for (int k = PG_LEN; k < PG_CD; k++) memcpy(z->cd[k].c, CI_SIZE, sizeof(Cdf));
  memcpy(z->cd[PG_CD].c, CI_FLAT, sizeof(Cdf)); memcpy(z->cd[PG_CS].c, CI_SIZE, sizeof(Cdf));
  for (int k = PG_PA; k < PG_LDY; k++) memcpy(z->cd[k].c, CI_SIZE, sizeof(Cdf));
  for (int k = PG_LDY; k < PG_NCDF; k++) memcpy(z->cd[k].c, CI_FLAT, sizeof(Cdf));
  for (int k = PG_NCDF; k < nc; k++) memcpy(z->cd[k].c, CI_FLAT, sizeof(Cdf));
  for (int k = 0; k < PG_NBITS; k++) z->bs[k] = 0x80000000u;
  z->xa = z->xa2 = z->xb = RANS_L;
  if (!enc) {
    z->dp = in; z->dend = in + il;
    if (il > TAILB) z->dsafe = z->dend - TAILB; else tail_switch(z);
  }
  return 1;
}
static void pcoder_free(Coder *z) { free(z->cd); free(z->bs); free(z->rec); z->cd = NULL; z->bs = NULL; z->rec = NULL; }

/* Between units of work (64 bytes, or 16 tokens in modes B and C): packing closes the chunk when its buffer is nearly full,
   unpacking opens the next chunk when this one is used up. 0 when the coder cannot go on. */
FINL int punit(Coder *z, FS *f, const int enc)
{
  if (enc) {
    if ((size_t)(f->rp - z->rec) + MAXSYM > REC_CAP) {
      z->nrec = (size_t)(f->rp - z->rec); chunk_flush(z); f->rp = z->rec; f->par = 0;
      if (z->out.fail) return 0;
    }
    z->nblk++;
  } else {
    if (!z->nleft || f->ip > z->dsafe) {
      z->xa = f->xa; z->xa2 = f->xa2; z->xb = f->xb; z->dp = f->ip;
      if ((f->ip > z->dsafe && !tail_switch(z)) || (!z->nleft && !chunk_begin(z))) { z->bad = 1; return 0; }
      f->xa = z->xa; f->xa2 = z->xa2; f->xb = z->xb; f->ip = z->dp;
    }
    z->nleft--;
  }
  return 1;
}
FINL void pfs_open(FS *f, Coder *z, const int enc) { f->xa = z->xa; f->xa2 = z->xa2; f->xb = z->xb; f->par = 0; f->ip = z->dp; f->rp = enc ? z->rec : NULL; }
/* The end of a coded stream. Packing writes the last chunk; unpacking checks that the data ended exactly here. */
static void pfs_close(FS *f, Coder *z, const int enc)
{
  if (enc) { z->nrec = (size_t)(f->rp - z->rec); chunk_flush(z); return; }
  z->xa = f->xa; z->xa2 = f->xa2; z->xb = f->xb; z->dp = f->ip;
  if (z->nleft || z->xa != RANS_L || z->xa2 != RANS_L || z->xb != RANS_L || z->dp != z->dend) z->bad = 1;
}

/* The fitted linear prediction of the max level's second model (see px_byte_max2): a prediction from the byte to the
   left, how far up to ten neighbours lie from it and, for a byte that leans on others, the steps those took. Its weights
   are the least-squares fit to the bytes coded so far in the band. The sums of the products of the inputs, and of each
   input with the value that came, are kept exactly; they are halved every PFIT_HALF bytes so that the distant past counts
   less, and every PFIT_EVERY bytes the weights take one Gauss-Seidel step toward the solution, pulled a little toward
   the weights they started from. Whole numbers throughout: an input is below 256 in size, a sum below 2^31, a weight at
   most 4 (as 2^18), and the largest intermediate value below 2^53. */
#define PGN 20                                  /* most inputs: ten neighbours and five for each of two bytes leaned on */
#define PFIT_EVERY 64
#define PFIT_HALF 16384
#define PFIT_NU 64
typedef struct { i64 c[PGN * (PGN + 1) / 2], b[PGN]; i32 w[PGN], w0[PGN], x[PGN]; int n, cnt, base; } PFit;
FINL int pfit_predict(const PFit *f)
{
  i32 acc = 32768;
  for (int i = 0; i < f->n; i++) acc += f->w[i] * f->x[i];
  const int v = f->base + (acc >> 16);
  return v < 0 ? 0 : (v > 255 ? 255 : v);
}
static NOINL void pfit_step(PFit *f)
{
  const int n = f->n;
  for (int i = 0; i < n; i++) {
    const i64 *ci = f->c + i * (i + 1) / 2;
    i64 s = f->b[i] * 65536 + (i64)PFIT_NU * f->w0[i];
    for (int j = 0; j < i; j++) s -= ci[j] * f->w[j];
    for (int j = i + 1; j < n; j++) s -= f->c[j * (j + 1) / 2 + i] * f->w[j];
    const i64 v = s / (ci[i] + PFIT_NU);
    f->w[i] = (i32)(v > 262144 ? 262144 : (v < -262144 ? -262144 : v));
  }
}
/* The byte is known: y is how far it lay from the byte to the left. */
FINL void pfit_learn(PFit *f, const int y)
{
  i64 *c = f->c; const int n = f->n;
  for (int i = 0; i < n; i++) { const i32 xi = f->x[i]; for (int j = 0; j <= i; j++) *c++ += xi * f->x[j]; f->b[i] += xi * y; }
  if (!(++f->cnt % PFIT_EVERY)) {
    pfit_step(f);
    if (f->cnt >= PFIT_HALF) { for (int i = 0; i < n * (n + 1) / 2; i++) f->c[i] /= 2; for (int i = 0; i < n; i++) f->b[i] /= 2; f->cnt = PFIT_HALF / 2; }
  }
}

/* The adaptive linear prediction of one byte (see plin_prep): its inputs, the part of the sum that is ready before the
   pixel's own bytes are known, the byte to the left, and the byte the lean looks back to (with a mask: is there one). */
typedef struct { i32 x[12]; i32 acc, energy; int base, ca, m7, pred; } PLin;

typedef struct {
  Cdf *cd; u32 *bs; u8 *U;                        /* tables; the pixel bytes of the whole image, each row behind its filter byte */
  int bpp, direct, old; i8 src[8];                /* old: a file of the earlier PNG coding is being read; src: which earlier byte of the pixel a byte leans on, or -1 */
  size_t pos0, rb, stride; int up, up2; u32 row;  /* the current row: where it starts, its bytes, whether the row above (and the one above that) may be looked at, its number */
  u8 *ec, *ep; i8 *rc, *rp; void *rowmem;         /* per byte of the current and the previous row: size class, signed miss */
  u8 *am, *amp, *af, *afp;                        /* max level, second model: how far the median and the fitted prediction were off */
  i16 m[8];                                       /* this pixel: how far each byte was from its prediction before the lean */
  i32 lw[8][12];                                  /* the weights of the adaptive linear prediction, per byte of the pixel */
  PLin lin[8];                                    /* the prediction being prepared for the next byte of each kind */
  PFit *fit;                                      /* max level, second model: the fitted predictions, PX_FITS of them (see px_byte_max2) */
  int ycc, gx, gy;                                /* the bytes are (Y, Cb, Cr); where the JPEG's 8 x 8 blocks begin */
} PX;

#define PX_FITS 16                               /* one for each byte of the pixel, and for a decoded JPEG three more for each of its three planes */
/* ycc: the bytes are (Y, Cb, Cr), none leans on another (0, or 1 + where the JPEG's blocks begin); fits: the max level's second model is used */
static int px_init(PX *p, const Png *g, Coder *z, u8 *U, int old, int ycc, int fits)
{
  const size_t rbmax = (size_t)(((u64)g->w * (u64)g->chans * (u64)g->depth + 7) / 8) + 2;
  memset(p, 0, sizeof *p);
  p->cd = z->cd; p->bs = z->bs; p->U = U; p->bpp = g->bpp; p->direct = g->ctype == 3 || g->depth < 8; p->old = old;
  for (int k = 0; k < 8; k++) p->src[k] = -1;
  if (g->depth == 8 && (g->ctype == 2 || g->ctype == 6)) { p->src[1] = 0; p->src[2] = 1; }
  else if (g->depth == 16) {
    for (int k = 1; k < g->bpp; k += 2) p->src[k] = (i8)(k - 1);                 /* a low byte leans on its high byte */
    if (g->ctype == 2 || g->ctype == 6) { p->src[2] = 0; p->src[4] = 2; }
  }
  if (ycc) { p->ycc = 1; p->gx = (ycc - 1) & 7; p->gy = (ycc - 1) >> 3; for (int k = 0; k < 8; k++) p->src[k] = -1; }
  for (int k = 0; k < 8; k++) { if (p->src[k] >= 0) p->lw[k][7] = 65536; else { p->lw[k][0] = 49152; p->lw[k][1] = -32768; } }      /* the step of the byte before, or most of the plane through three neighbours */
  if (rbmax > ((size_t)-1 - PX_FITS * sizeof(PFit)) / 8) return 0;
  p->rowmem = calloc(1, rbmax * 8 + (fits ? PX_FITS * sizeof(PFit) : 0));
  if (!p->rowmem) return 0;
  p->ec = (u8 *)p->rowmem; p->ep = p->ec + rbmax; p->rc = (i8 *)(p->ep + rbmax); p->rp = p->rc + rbmax;
  p->am = (u8 *)(p->rp + rbmax); p->amp = p->am + rbmax; p->af = p->amp + rbmax; p->afp = p->af + rbmax;
  if (fits) p->fit = (PFit *)(void *)(p->afp + rbmax);
  return 1;
}
/* The adaptive linear prediction of a byte: the byte to the left plus a weighted sum of how far other bytes lie from it
   (above, above-left, above-right, two to the left, two above, above and two to either side) and, for a byte that leans
   on another, of the steps that byte took between the same places. The weights start as the plane through three
   neighbours (or the lean) and move toward whatever would have predicted each byte once it is known (normalized LMS).
   It is not used as the prediction itself, only as a context: how far it lies from the median prediction.

   Unpacking, a byte's context has to be ready before the byte can be read, so the sum is split: plin_prep adds up
   everything that does not hang on the pixel's own bytes, one pixel ahead, and plin_predict adds the one input that
   does. All of it is whole-number arithmetic: every term is below 2^26 and the energy below 2^20. */
FINL void plin_prep(const PX *p, PLin *l, const size_t x, const int ch)
{
  const u8 *U = p->U; const size_t q = p->pos0 + x; const int bpp = p->bpp, up = p->up, hasa = x > (size_t)bpp, s = p->src[ch];
  const int hasd = up && x + (size_t)bpp <= p->rb;
  const int A = hasa ? U[q - bpp] : (up ? U[q - p->stride] : 0), B = up ? U[q - p->stride] : A;
  const int C = up && hasa ? U[q - p->stride - bpp] : A, D = hasd ? U[q - p->stride + bpp] : B;
  const int aa = x > 2 * (size_t)bpp ? U[q - 2 * bpp] : A, bb = p->up2 ? U[q - 2 * p->stride] : B;
  const int nee = up && x + 2 * (size_t)bpp <= p->rb ? U[q - p->stride + 2 * bpp] : D, nww = up && x > 2 * (size_t)bpp ? U[q - p->stride - 2 * bpp] : C;
  i32 *X = l->x; const i32 *w = p->lw[ch];
  X[0] = B - A; X[1] = C - A; X[2] = D - A; X[3] = aa - A; X[4] = bb - A; X[5] = nee - A; X[6] = nww - A;
  X[7] = X[8] = X[9] = X[10] = X[11] = 0;
  l->ca = 0; l->m7 = 0;
  if (s >= 0 && hasa) {
    const int ca = U[q - bpp - ch + s];
    l->ca = ca; l->m7 = -1;
    if (up) { X[8] = U[q - p->stride - ch + s] - ca; X[9] = U[q - p->stride - bpp - ch + s] - ca; X[10] = hasd ? U[q - p->stride + bpp - ch + s] - ca : X[8]; }
  }
  i32 acc = 32768, en = 16;
  for (int k = 0; k < 12; k++) { acc += w[k] * X[k]; en += X[k] * X[k]; }
  l->acc = acc; l->energy = en; l->base = A;
}
FINL int plin_predict(const PX *p, PLin *l, const size_t x, const int ch)
{
  /* the byte before this one in the pixel (the one before that, harmlessly, if this byte leans on nothing) */
  const i32 x7 = ((i32)p->U[p->pos0 + x - (size_t)ch + (size_t)(p->src[ch] + 1) - 1] - l->ca) & l->m7;
  const int v = l->base + ((l->acc + p->lw[ch][7] * x7) >> 16);
  l->x[7] = x7; l->energy += x7 * x7;
  return l->pred = v < 0 ? 0 : (v > 255 ? 255 : v);
}
/* The byte is known: move the weights, and prepare the same byte of the next pixel. */
FINL void plin_learn(PX *p, PLin *l, const size_t x, const int ch, const int actual)
{
  /* the step: the miss divided by the energy of the inputs, as a multiplication by the reciprocal of its leading five bits */
  const int n = bitlen((u32)l->energy);
  const i32 g = ((actual - l->pred) * (i32)PLR[(l->energy >> (n - 5)) & 15]) >> n;
  i32 *w = p->lw[ch];
  for (int k = 0; k < 12; k++) { const i32 v = w[k] + g * l->x[k]; w[k] = v > 262144 ? 262144 : (v < -262144 ? -262144 : v); }
  if (x + (size_t)p->bpp <= p->rb) plin_prep(p, l, x + (size_t)p->bpp, ch);
}
FINL void px_row_begin(PX *p, size_t pos0, size_t rb, int up, int up2, u32 row)
{
  u8 *t = p->ec; p->ec = p->ep; p->ep = t;
  i8 *s = p->rc; p->rc = p->rp; p->rp = s;
  t = p->am; p->am = p->amp; p->amp = t; t = p->af; p->af = p->afp; p->afp = t;
  p->pos0 = pos0; p->rb = rb; p->stride = rb + 1; p->up = up; p->up2 = up2; p->row = row;
  if (!p->direct && !p->old) for (int ch = 0; ch < p->bpp && (size_t)ch < rb; ch++) plin_prep(p, &p->lin[ch], 1 + (size_t)ch, ch);
}

#define pq(v) PQT[(v) + 1024]                     /* a signed difference (within +-1023) in 13 steps: 0, 1, 2, 3-4, 5-8, 9-16, more, either way */

/* One byte of a row, x counted from 1; ch is its place in the pixel. coded 0: the value is already known (inside a match,
   or a pixel that a drawing token gave) and only the model's memory of it is updated. */
FINL void px_byte(PX *p, FS *f, Coder *z, const int enc, const int coded, const size_t x, const int ch)
{
  u8 *U = p->U; const size_t q = p->pos0 + x; const int bpp = p->bpp, up = p->up, hasa = x > (size_t)bpp;
  if (p->direct) {
    if (coded) {
      const int a = hasa ? U[q - bpp] : -1, b = up ? U[q - p->stride] : -1;
      const u32 h = ((u32)(a + 1) * 0x9E3779B1u) ^ ((u32)(b + 1) * 0x85EBCA6Bu);
      const int hi = fsym1(f, enc, enc ? U[q] >> 4 : 0, p->cd + PG_TH + (h >> 20));
      const int lo = fsym1(f, enc, enc ? U[q] & 15 : 0, p->cd + PG_TLO + (((h >> 16) ^ ((u32)hi * 0x1F3Bu)) & 0xFFFF));
      if (!enc) U[q] = (u8)(hi * 16 + lo);
    }
    return;
  }
  const int a = hasa ? U[q - bpp] : -1;
  int b = -1, c = -1, d = -1, P, en = 0;
  if (up) { const u8 *v = U + q - p->stride; b = v[0]; if (hasa) c = v[-bpp]; d = x + (size_t)bpp <= p->rb ? v[bpp] : b; }
  if (a < 0) P = b < 0 ? 0 : b;
  else if (b < 0) P = a;
  else { const int mx = a > b ? a : b, mn = a < b ? a : b; P = c >= mx ? mn : (c <= mn ? mx : a + b - c); }
  const int Ps = P, s = p->src[ch];
  if (s >= 0) { P += p->m[s]; P = P < 0 ? 0 : (P > 255 ? 255 : P); }
  if (b >= 0) { en = iabs(b - d); if (c >= 0) en += iabs(a - c) + iabs(b - c); }
  const int ea = hasa ? p->ec[x - bpp] : 0, eb = up ? p->ep[x] : 0, ecx = s >= 0 ? imin(p->ec[x - ch + s], 3) : 0;
  PLin *lin = &p->lin[ch];
  const int old = p->old, lq = old ? 6 : pq(plin_predict(p, lin, x, ch) - P);
  int r = 0, am = 0, cls = 0;
  if (enc || !coded) { r = (i8)(u8)(U[q] - P); am = iabs(r); cls = PRC[am]; }
  if (coded) {
    /* the earlier coding knew no linear prediction: its first table went by the energy alone, its signs by the sign above */
    const int t1 = old ? (ch * 24 + PEQ[en]) * 4 : ((ch * 13 + lq) * 8 + PE8[en]) * 4;
    cls = fsym2(f, enc, cls, p->cd + PG_T1 + t1 + ecx, p->cd + PG_T2 + ((ch * 16 + ea) * 16 + eb) * 4 + ecx);
    if (cls > 13) { z->bad = 1; cls = 0; }
    const int nb = PCN[cls];
    if (nb) am = fextra(f, enc, am - PCB[cls], p->bs + PG_X + (ch * 16 + cls) * 40, nb, PCB[cls]);
    else if (!enc) am = PCB[cls];
    if (am && am < 128) {
      const int s1 = s >= 0 ? sg3(p->rc[x - ch + s]) : 1, s2 = hasa ? sg3(p->rc[x - bpp]) : 1;
      const int s3 = old ? (up ? sg3(p->rp[x]) : 1) : (lq < 6 ? 0 : (lq > 6 ? 2 : 1));
      const int neg = fbit(f, enc, r < 0, p->bs + PG_S + ((ch * 9 + s1 * 3 + s2) * 16 + cls) * 3 + s3);
      if (!enc) r = neg ? -am : am;
    } else if (!enc) r = am ? -128 : 0;
    if (!enc) U[q] = (u8)(P + r);
  }
  if (!old) plin_learn(p, lin, x, ch, U[q]);
  p->ec[x] = (u8)cls; p->rc[x] = (i8)r; p->m[ch] = (i16)(U[q] - Ps);
}

/* ---------- PNG: pictures that were JPEGs ----------
   A JPEG holds a brightness Y and two colour values Cb and Cr for each pixel, and its decoder turns the three whole
   numbers into red, green and blue: R = Y + f(Cr), B = Y + g(Cb), G = Y + h(Cb, Cr), each held to 0..255. Only about
   a quarter of all (R, G, B) come out of that, so a PNG that was written from a decoded JPEG can be told from any other
   picture: every pixel is one of them. For such a band the three numbers that went in are coded instead of the three that
   came out: nothing is spent on colours that cannot occur, and Cb and Cr are two smooth planes that cost little. No byte
   leans on another then.

   The conversion is libjpeg's (the one in libjpeg-turbo, so Android, ImageMagick, OpenCV, Pillow and most others). A
   decoder whose green table differs from it here and there by one is followed by a list of those places; a pixel that
   still does not fit (after clipping at 0 or 255 it may fit no nearby triple) is listed with how far it is off:
     u8 where the JPEG's 8 x 8 blocks begin: column + 8 * row, each 0..7 (the max level's second model uses it)
     u8 changes, per change u8 Cb, u8 Cr, u8 by how much (1 or 255)
     number of pixels listed, per pixel: how many pixels after the one listed before, then the three differences
   (numbers in 7-bit groups, lowest first). This goes behind the band's first byte when that has 16 added to it.
   It pays where pixels go through the pixel model, so the packer takes the route only if at most one pixel has to be
   listed for every 256 that do not repeat (see prows_repeats), and not at all for a band that is nearly all repeats. */
#define YC_G(cb, cr) ((YC_GB[cb] + YC_GR[cr]) >> 16)
FINL int clamp255(int v) { return v < 0 ? 0 : (v > 255 ? 255 : v); }
/* (Y, Cb, Cr) to the pixel; gd: the changes to the green table, or NULL. */
FINL void ycc_rgb(const u8 *s, const i8 *gd, u8 *o)
{
  const int y = s[0], cb = s[1], cr = s[2];
  o[0] = (u8)clamp255(y + YC_RR[cr]); o[1] = (u8)clamp255(y + YC_G(cb, cr) + (gd ? gd[cb << 8 | cr] : 0)); o[2] = (u8)clamp255(y + YC_BB[cb]);
}
/* The (Y, Cb, Cr) that gives the pixel: 1 if there is one (in o). If not, 0; near (if given) is then set to Cb * 256 + Cr
   and the sign of the change, in bit 16 for minus, when a green table one off at that place would give the pixel, else
   to -1. */
static int ycc_find(const int R, const int G, const int B, const i8 *gd, u8 *o, int *near)
{
  const int cr0 = ((32768 * R - 27439 * G - 5329 * B + 32768) >> 16) + 128;
  if (near) *near = -1;
  if (R > 0 && R < 255 && G > 0 && G < 255 && B > 0 && B < 255) {       /* nothing was clipped: red and blue give Y and Cb for each Cr tried */
    for (int k = 0; k < 5; k++) {
      const int cr = cr0 + ((k + 1) >> 1) * (k & 1 ? -1 : 1);
      if ((unsigned)cr > 255) continue;
      const int y = R - YC_RR[cr], v = B - y + 256;
      if ((unsigned)y > 255 || (unsigned)v > 511) continue;
      const int cb = YC_IB[v];
      if (cb < 0) continue;
      const int dg = G - (y + YC_G(cb, cr) + (gd ? gd[cb << 8 | cr] : 0));
      if (!dg) { o[0] = (u8)y; o[1] = (u8)cb; o[2] = (u8)cr; return 1; }
      if (near && *near < 0 && (dg == 1 || dg == -1)) *near = (cb << 8 | cr) | (dg < 0 ? 1 << 16 : 0);
    }
    return 0;
  }
  /* clipped somewhere: any Y between the bounds the three bytes set will do; look around the Cb and Cr of the usual formula */
  const int cb0 = ((-11059 * R - 21709 * G + 32768 * B + 32768) >> 16) + 128, y0 = (19595 * R + 38470 * G + 7471 * B + 32768) >> 16;
  for (int r = 0; r <= 12; r++)
    for (int dcb = -r; dcb <= r; dcb++) {
      const int cb = cb0 + dcb, edge = dcb == -r || dcb == r;
      if ((unsigned)cb > 255) continue;
      for (int dcr = -r; dcr <= r; dcr += edge ? 1 : (r ? 2 * r : 1)) {
        const int cr = cr0 + dcr;
        if ((unsigned)cr > 255) continue;
        const int ov[3] = { YC_RR[cr], YC_G(cb, cr) + (gd ? gd[cb << 8 | cr] : 0), YC_BB[cb] }, pv[3] = { R, G, B };
        int lo = 0, hi = 255;
        for (int k = 0; k < 3; k++) {
          const int t = pv[k] - ov[k];
          if (pv[k] == 0) { if (t < hi) hi = t; }
          else if (pv[k] == 255) { if (t > lo) lo = t; }
          else { if (t > lo) lo = t; if (t < hi) hi = t; }
        }
        if (lo <= hi) { o[0] = (u8)(y0 < lo ? lo : (y0 > hi ? hi : y0)); o[1] = (u8)cb; o[2] = (u8)cr; return 1; }
      }
    }
  return 0;
}
/* Where the JPEG's blocks begin: the column and the row, of eight, across whose left and upper edge brightness jumps most.
   U holds (Y, Cb, Cr) already. Column + 8 * row. */
static int ycc_grid(const Png *g, const u8 *U, u32 y0, u32 y1)
{
  const int bpp = g->bpp; const size_t stride = (size_t)g->w * (size_t)bpp + 1, w = g->w;
  u64 dx[8], dy[8], nx[8], ny[8]; int ox = 0, oy = 0;
  memset(dx, 0, sizeof dx); memset(dy, 0, sizeof dy); memset(nx, 0, sizeof nx); memset(ny, 0, sizeof ny);
  for (u32 y = y0; y < y1; y++) {
    const u8 *r = U + (size_t)y * stride + 1;
    for (size_t x = 1; x < w; x++) { dx[x & 7] += (u32)iabs(r[x * (size_t)bpp] - r[(x - 1) * (size_t)bpp]); nx[x & 7]++; }
    if (y > y0) { const u8 *ra = r - stride; for (size_t x = 0; x < w; x++) { dy[y & 7] += (u32)iabs(r[x * (size_t)bpp] - ra[x * (size_t)bpp]); ny[y & 7]++; } }
  }
  for (int k = 0; k < 8; k++) { dx[k] = nx[k] ? dx[k] * 256 / nx[k] : 0; dy[k] = ny[k] ? dy[k] * 256 / ny[k] : 0; }      /* the mean jump, in 256ths */
  for (int k = 1; k < 8; k++) { if (dx[k] > dx[ox]) ox = k; if (dy[k] > dy[oy]) oy = k; }
  return ox + 8 * oy;
}
int imgpack_debug_png_ycc = -1;           /* test hook: 0 keeps the packer from coding bands as (Y, Cb, Cr) */

/* Packing: if nearly all of the band's pixels are outputs of the conversion, they become (Y, Cb, Cr) in place; keep
   gets the band's bytes as they were, to be put back once the band is coded, and hdr the lists for the unpacker.
   maxlist: how many pixels may be listed. 1 done, 0 not such a band (nothing changed), -1 out of memory. */
static int ycc_enc(const Png *g, u8 *U, u32 y0, u32 y1, u8 **keep, Buf *hdr, size_t maxlist)
{
  if (g->depth != 8 || (g->ctype != 2 && g->ctype != 6) || g->interlace || imgpack_debug_png_ycc == 0) return 0;
  const int bpp = g->bpp; const size_t stride = (size_t)g->w * (size_t)bpp + 1, w = g->w;
  const u32 rows = y1 - y0; const size_t npix = (size_t)rows * w;
  u8 *band = U + (size_t)y0 * stride, o[3];
  if (!npix) return 0;
  {                                               /* a quick look first: a picture that never was a JPEG fails on most pixels */
    const size_t step = npix / 2048 + 1; size_t tried = 0, off = 0;
    for (size_t i = 0; i < npix; i += step) {
      const u8 *px = band + (i / w) * stride + 1 + (i % w) * (size_t)bpp;
      tried++; off += !ycc_find(px[0], px[1], px[2], NULL, o, NULL);
    }
    if (off * 8 > tried) return 0;
  }
  u8 *copy = (u8 *)malloc((size_t)rows * stride), *cell = (u8 *)calloc(65536, 1); i8 *gd = (i8 *)calloc(65536, 1);
  Buf left = { 0, 0, 0, 0 };                      /* the pixels that did not fit at first: their numbers, four bytes each */
  int ok = copy && cell && gd, rc = 0;
  size_t nleft = 0;
  if (ok) {
    memcpy(copy, band, (size_t)rows * stride);
    for (size_t i = 0; i < npix && ok; i++) {
      u8 *px = band + (i / w) * stride + 1 + (i % w) * (size_t)bpp; int near;
      if (ycc_find(px[0], px[1], px[2], NULL, o, &near)) { cell[o[1] << 8 | o[2]] |= 1; px[0] = o[0]; px[1] = o[1]; px[2] = o[2]; }
      else {
        if (near >= 0) cell[near & 0xFFFF] |= near >> 16 ? 4 : 2;
        buf_u32(&left, (u32)i);
        if (++nleft > npix / 16 + 16) ok = 0;     /* not a decoded JPEG after all */
      }
    }
    if (left.fail) { ok = 0; rc = -1; }
  } else rc = -1;
  if (ok) {
    Buf ex = { 0, 0, 0, 0 }; u32 nch = 0, nex = 0; size_t last = (size_t)-1;
    buf_put(hdr, 0); buf_put(hdr, 0);             /* the green table's changes: places no pixel fits as it is, and that pixels fit if it is one off, all the same way */
    for (int c = 0; c < 65536 && nch < 255; c++) if (cell[c] == 2 || cell[c] == 4) {
      gd[c] = cell[c] == 2 ? 1 : -1; nch++;
      buf_put(hdr, (u8)(c >> 8)); buf_put(hdr, (u8)c); buf_put(hdr, (u8)gd[c]);
    }
    for (size_t k = 0; k < nleft; k++) {
      const size_t i = rd_u32(left.d + 4 * k);
      const u8 *src = copy + (i / w) * stride + 1 + (i % w) * (size_t)bpp; u8 *px = band + (i / w) * stride + 1 + (i % w) * (size_t)bpp;
      if (ycc_find(src[0], src[1], src[2], gd, o, NULL)) { px[0] = o[0]; px[1] = o[1]; px[2] = o[2]; continue; }
      /* listed: the triple of the usual formula, and what its pixel lacks */
      const int R = src[0], G = src[1], B = src[2]; u8 back[3];
      px[0] = (u8)((19595 * R + 38470 * G + 7471 * B + 32768) >> 16);
      px[1] = (u8)clamp255(((-11059 * R - 21709 * G + 32768 * B + 32768) >> 16) + 128);
      px[2] = (u8)clamp255(((32768 * R - 27439 * G - 5329 * B + 32768) >> 16) + 128);
      ycc_rgb(px, gd, back);
      buf_var(&ex, (u32)(i - last - 1)); last = i; nex++;
      for (int c = 0; c < 3; c++) buf_put(&ex, (u8)(src[c] - back[c]));
    }
    if ((size_t)nex > maxlist) ok = 0;            /* too many to list */
    else {
      buf_var(hdr, nex); buf_write(hdr, ex.d, ex.n);
      if (hdr->fail || ex.fail) { ok = 0; rc = -1; } else { hdr->d[0] = (u8)ycc_grid(g, U, y0, y1); hdr->d[1] = (u8)nch; }
    }
    free(ex.d);
  }
  if (ok) { *keep = copy; rc = 1; }
  else { if (copy) memcpy(band, copy, (size_t)rows * stride); free(copy); free(hdr->d); memset(hdr, 0, sizeof *hdr); }
  free(cell); free(gd); free(left.d);
  return rc;
}
/* Unpacking: the length of the lists at in (0 if they are damaged). */
static size_t ycc_lists(const u8 *in, size_t il)
{
  const u8 *p = in, *end = in + il; u32 nex, gap;
  if (il < 2 || in[0] > 63 || (size_t)in[1] * 3 > il - 2) return 0;
  p += 2 + (size_t)in[1] * 3;
  if (!rd_var(&p, end, &nex)) return 0;
  for (u32 k = 0; k < nex; k++) { if (!rd_var(&p, end, &gap) || (size_t)(end - p) < 3) return 0; p += 3; }
  return (size_t)(p - in);
}
/* Unpacking: the band's (Y, Cb, Cr) back to pixels, by the lists at in (which ycc_lists has checked). A BAND_ state. */
static int ycc_dec(const Png *g, u8 *U, u32 y0, u32 y1, const u8 *in, size_t il)
{
  const int bpp = g->bpp; const size_t stride = (size_t)g->w * (size_t)bpp + 1, w = g->w, npix = (size_t)(y1 - y0) * w;
  u8 *band = U + (size_t)y0 * stride; const u8 *p = in + 2, *end = in + il;
  i8 *gd = NULL;
  if (in[1]) {
    gd = (i8 *)calloc(65536, 1);
    if (!gd) return BAND_NOMEM;
    for (int k = 0; k < in[1]; k++, p += 3) gd[p[0] << 8 | p[1]] = (i8)p[2];
  }
  for (u32 y = y0; y < y1; y++) {
    u8 *px = U + (size_t)y * stride + 1;
    for (size_t x = 0; x < w; x++, px += bpp) ycc_rgb(px, gd, px);
  }
  free(gd);
  u32 nex = 0, gap = 0; size_t i = (size_t)-1;
  rd_var(&p, end, &nex);
  for (u32 k = 0; k < nex; k++) {
    rd_var(&p, end, &gap);
    i += (size_t)gap + 1;
    if (i >= npix) return BAND_BAD;
    u8 *px = band + (i / w) * stride + 1 + (i % w) * (size_t)bpp;
    for (int c = 0; c < 3; c++) px[c] = (u8)(px[c] + p[c]);
    p += 3;
  }
  return BAND_OK;
}

/* ---------- PNG, mode A: all pixels, in bands of rows that are coded independently ---------- */
typedef struct { const Png *g; u8 *U; int level, old; } PJob;      /* old: unpacking a file of the earlier PNG coding, whose bands have no first byte and are all plain */
typedef struct {
  const PJob *job; int enc, state;
  u32 y0, y1;                                     /* rows; an interlaced image is one band holding every pass */
  const u8 *in; size_t il;
  int ycc; size_t hl; Buf hdr;                    /* the band's pixels are (Y, Cb, Cr): 0, or 1 + where the JPEG's blocks begin; unpacking, the length of the lists behind the first byte; packing, the lists */
  Coder z;
} PBand;

FINL int prow_code(PX *p, FS *f, Coder *z, const int enc, u32 *cnt)
{
  u8 *U = p->U; const int bpp = p->bpp;
  if (!((*cnt)++ & 63) && !punit(z, f, enc)) return 0;
  const int ft = fsym1(f, enc, enc ? U[p->pos0] : 0, p->cd + PG_TF + (p->up ? imin(U[p->pos0 - p->stride], 5) : 6));
  if (!enc) { if (ft > 4) { z->bad = 1; return 0; } U[p->pos0] = (u8)ft; }
  for (size_t x = 1; x <= p->rb; x += (size_t)bpp)
    for (int ch = 0; ch < bpp; ch++) {
      if (!((*cnt)++ & 63) && !punit(z, f, enc)) return 0;
      px_byte(p, f, z, enc, 1, x + (size_t)ch, ch);
    }
  return !z->bad;
}
/* ---------- PNG: drawings ----------
   Screenshots, charts and drawings have large areas of one colour, colours that come back again and again, and shapes that
   repeat. For them a band can be coded pixel by pixel as tokens instead of byte by byte:
     the pixel equals the one to the left, above, above-left or above-right;
     or it is in the colour cache (256 places, by a hash of the colour; a place is named by its number, in the context of
       the colours to the left and above);
     or it starts a match: some number of pixels are copied from further back, at one of the last three distances used
       or at a new one, given as rows up and columns across;
     or none of these: the pixel's bytes go through the pixel model as usual, and the colour enters the cache.
   The packer finds matches with a hash chain over three-pixel strings, and tries one only where the pixel differs from its
   neighbours. Which of the two ways a band uses is its first byte; the packer tries both on a few stripes of rows. */
enum { PK_LIT = 0, PK_W, PK_N, PK_NW, PK_NE, PK_CACHE, PK_REP0, PK_REP1, PK_REP2, PK_NEW, PK_COPY };
#define FLWIN (1u << 20)                     /* how many pixels back the packer looks for a match */
typedef struct {
  size_t seg0, stride; u32 w, rows;               /* the rows a match may reach into: where they start, bytes and pixels per row, how many */
  u32 rep[3], left; size_t srcoff; u32 srccol;    /* the last three distances; pixels still to copy, where the next one comes from */
  u64 cache[256]; u8 cvalid[256]; int usecache;
  u8 *kc, *kp; int pk; void *kmem;                /* which kind of token gave each pixel of this row and of the row above; the kind before */
  u32 *head, *prev; size_t ins;                   /* packing: where each three-pixel hash was last seen, the chain, how far it is filled in */
  u32 ev;
} PFlat;

FINL u64 pxv(const u8 *p, int bpp)                /* a pixel as a number, the same on any CPU */
{
  u64 v = 0;
  for (int k = 0; k < bpp; k++) v |= (u64)p[k] << (8 * k);
  return v;
}
FINL u32 pxh(u64 v) { return (u32)((v * 0x9E3779B97F4A7C15ull) >> 56); }
FINL size_t flat_off(const PFlat *t, size_t pix, int bpp) { return t->seg0 + (pix / t->w) * t->stride + 1 + (pix % t->w) * (size_t)bpp; }

static void flat_free(PFlat *t) { free(t->kmem); free(t->head); free(t->prev); }
static int flat_init(PFlat *t, const Png *g, int enc)
{
  memset(t, 0, sizeof *t);
  t->kmem = calloc((size_t)g->w + 2, 2);
  if (enc) { t->head = (u32 *)calloc(65536, sizeof(u32)); t->prev = (u32 *)calloc(FLWIN, sizeof(u32)); }
  if (!t->kmem || (enc && (!t->head || !t->prev))) { flat_free(t); return 0; }
  t->kc = (u8 *)t->kmem; t->kp = t->kc + g->w + 2;
  t->usecache = g->bpp > 1;
  return 1;
}
static void flat_segment(PFlat *t, size_t seg0, size_t stride, u32 w, u32 rows)    /* a new run of rows: matches start afresh */
{
  t->seg0 = seg0; t->stride = stride; t->w = w; t->rows = rows;
  t->rep[0] = t->rep[1] = t->rep[2] = 0; t->left = 0; t->ins = 0; t->pk = 0;
  if (t->head) memset(t->head, 0, 65536 * sizeof(u32));
}
/* Packing: how many pixels from pixel i on equal those from pixel j on (j < i), at most max. */
static u32 flat_mlen(const PFlat *t, const u8 *U, int bpp, size_t i, size_t j, u32 max)
{
  size_t oi = flat_off(t, i, bpp), oj = flat_off(t, j, bpp); u32 ci = (u32)(i % t->w), cj = (u32)(j % t->w), n = 0;
  while (n < max && !memcmp(U + oi, U + oj, (size_t)bpp)) {
    n++; oi += (size_t)bpp; oj += (size_t)bpp;
    if (++ci == t->w) { ci = 0; oi++; }
    if (++cj == t->w) { cj = 0; oj++; }
  }
  return n;
}
/* Packing: the best match for pixel i: one of the last three distances if any gives a match at all, else a new distance
   with at least three pixels. Returns its length, or 0. */
static u32 flat_find(PFlat *t, const u8 *U, int bpp, size_t i, u32 max, u32 *dist, int *kind)
{
  u32 best = 0, bd = 0; int bk = 0;
  for (; t->ins < i; t->ins++) {                  /* enter the pixels before i into the chain */
    const size_t k = t->ins;
    if (k % t->w + 2 < t->w) {
      const u8 *q = U + flat_off(t, k, bpp);
      const u32 h = (u32)(((pxv(q, bpp) * 0x9E3779B97F4A7C15ull) ^ (pxv(q + bpp, bpp) * 0xC2B2AE3D27D4EB4Full) ^ (pxv(q + 2 * bpp, bpp) * 0x165667B19E3779F9ull)) >> 48);
      t->prev[k & (FLWIN - 1)] = t->head[h]; t->head[h] = (u32)k + 1;
    }
  }
  for (int k = 0; k < 3; k++) {
    const u32 d = t->rep[k];
    if (d && d <= i) { const u32 l = flat_mlen(t, U, bpp, i, i - d, max); if (l > best) { best = l; bd = d; bk = PK_REP0 + k; } }
  }
  if (i % t->w + 2 < t->w && max >= 3) {
    const u8 *q = U + flat_off(t, i, bpp);
    const u32 h = (u32)(((pxv(q, bpp) * 0x9E3779B97F4A7C15ull) ^ (pxv(q + bpp, bpp) * 0xC2B2AE3D27D4EB4Full) ^ (pxv(q + 2 * bpp, bpp) * 0x165667B19E3779F9ull)) >> 48);
    u32 cur = t->head[h];
    for (int steps = 32; cur && steps; steps--) {
      const size_t j = cur - 1;
      if (i - j > FLWIN) break;
      const u32 d = (u32)(i - j), dy = (d + t->w / 2) / t->w, adx = d > dy * t->w ? d - dy * t->w : dy * t->w - d;
      const u32 l = dy < 32768 && adx < 32768 ? flat_mlen(t, U, bpp, i, j, max) : 0;      /* rows and columns must each fit the 15 bits they are written in */
      if (l >= 3 && l > best + 2) { best = l; bd = d; bk = PK_NEW; }                  /* a new distance costs more to say than a repeated one */
      const u32 nx = t->prev[j & (FLWIN - 1)];
      if (nx >= cur) break;
      cur = nx;
    }
  }
  if (bk == PK_NEW) for (int k = 0; k < 3; k++) if (t->rep[k] == bd) bk = PK_REP0 + k;
  *dist = bd; *kind = bk;
  return best;
}
/* Packing: roughly how many half bits the next pixels of this row (at most 8, from column c) would cost without a match.
   Through the pixel model a byte costs 1 bit plus two for each bit of its distance from the median prediction, after
   the lean on the byte before (6 bits flat for a palette image or a low bit depth). A pixel after the first that equals
   a neighbour would be a token of its own and is counted as half a bit; not in palette images and low bit depths, where
   such tokens are dearer because dithering leaves few flat runs. */
static u32 flat_litcost(const PX *p, u32 c, u32 w, u32 n)
{
  const u8 *U = p->U; const int bpp = p->bpp; u32 bits = 0;
  if (n > 8) n = 8;
  if (n > w - c) n = w - c;
  for (u32 k = 0; k < n; k++) {
    int lean[8];
    if (k && !p->direct) {
      const u8 *v = U + p->pos0 + 1 + (size_t)(c + k) * (size_t)bpp;
      if (!memcmp(v, v - bpp, (size_t)bpp) || (p->up && (!memcmp(v, v - p->stride, (size_t)bpp) || !memcmp(v, v - p->stride - bpp, (size_t)bpp)
          || (c + k + 1 < w && !memcmp(v, v - p->stride + bpp, (size_t)bpp))))) { bits += 1; continue; }
    }
    for (int ch = 0; ch < bpp; ch++) {
      const size_t q = p->pos0 + 1 + (size_t)(c + k) * (size_t)bpp + (size_t)ch;
      const int a = c + k ? U[q - bpp] : -1, b = p->up ? U[q - p->stride] : -1, cc = p->up && c + k ? U[q - p->stride - bpp] : -1;
      int P = a < 0 ? (b < 0 ? 0 : b) : (b < 0 ? a : (cc >= (a > b ? a : b) ? (a < b ? a : b) : (cc <= (a < b ? a : b) ? (a > b ? a : b) : a + b - cc)));
      int r = U[q] - P;
      lean[ch] = r;
      if (p->src[ch] >= 0) r -= lean[p->src[ch]];
      bits += p->direct ? 12 : 2 + 4 * (u32)bitlen((u32)iabs(r));
    }
  }
  return bits;
}
FINL u32 fnum(FS *f, const int enc, u32 v, Cdf *tab, u32 *bits)      /* a number below 32768: its bit length as a symbol, then the bits under the top one */
{
  const int nb = fsym1(f, enc, enc ? bitlen(v) : 0, tab);
  if (nb < 2) return (u32)nb;
  return (u32)fextra(f, enc, enc ? (int)(v - (1u << (nb - 1))) : 0, bits + nb * 40, nb - 1, 1 << (nb - 1));
}

/* One row of a band that is coded as a drawing. row: its number within the run of rows that matches may reach into. */
FINL int prow_flat(PX *p, PFlat *t, FS *f, Coder *z, const int enc, const size_t row)
{
  u8 *U = p->U; const int bpp = p->bpp, up = p->up; const u32 w = t->w;
  if (!(t->ev++ & 7) && !punit(z, f, enc)) return 0;
  const int ft = fsym1(f, enc, enc ? U[p->pos0] : 0, p->cd + PG_TF + (up ? imin(U[p->pos0 - p->stride], 5) : 6));
  if (!enc) { if (ft > 4) { z->bad = 1; return 0; } U[p->pos0] = (u8)ft; }
  { u8 *x = t->kc; t->kc = t->kp; t->kp = x; }
  for (u32 c = 0; c < w; c++) {
    const size_t q = p->pos0 + 1 + (size_t)c * (size_t)bpp, pix = row * w + c;
    int kind = PK_COPY;
    if (!t->left) {
      const u64 vw = c ? pxv(U + q - bpp, bpp) : 0, vn = up ? pxv(U + q - p->stride, bpp) : 0;
      const u64 vnw = up && c ? pxv(U + q - p->stride - bpp, bpp) : 0, vne = up && c + 1 < w ? pxv(U + q - p->stride + bpp, bpp) : 0;
      const u64 v = enc ? pxv(U + q, bpp) : 0;
      const u32 max = (u32)((size_t)t->rows * w - pix < 32768 ? (size_t)t->rows * w - pix : 32768);
      u32 len = 0, dist = 0;
      if (!(t->ev++ & 7) && !punit(z, f, enc)) return 0;
      if (enc) {
        if (c && v == vw) kind = PK_W;
        else if (up && v == vn) kind = PK_N;
        else if (up && c && v == vnw) kind = PK_NW;
        else if (up && c + 1 < w && v == vne) kind = PK_NE;
        else {
          const u32 one = flat_litcost(p, c, w, 1);
          len = flat_find(t, U, bpp, pix, max, &dist, &kind);
          if (len) {                              /* is the match cheaper than the pixels it covers would be as literals? */
            const u32 n8 = len < 8 ? len : 8, cover = n8 < w - c ? n8 : w - c;
            const u32 lit = (u32)((u64)flat_litcost(p, c, w, cover) * len / cover), tok = (kind == PK_NEW ? 40u : 8u) + 4 * (u32)bitlen(len);
            if (tok >= lit) len = 0;
          }
          if (!len) kind = t->usecache && one >= 18 && t->cvalid[pxh(v)] && t->cache[pxh(v)] == v ? PK_CACHE : PK_LIT;
        }
      }
      const int eq = (c && up && vw == vn) | ((up && c && vn == vnw) << 1) | ((up && c + 1 < w && vn == vne) << 2) | ((up && c && vw == vnw) << 3);
      int far = 5;                                /* how different the pixels to the left and above are: in a busy area a pixel rarely repeats a neighbour */
      if (c && up) { int dd = 0; for (int k = 0; k < bpp; k++) dd += iabs((int)U[q - bpp + k] - (int)U[q - p->stride + k]); far = dd == 0 ? 0 : (dd < 3 ? 1 : (dd < 7 ? 2 : (dd < 15 ? 3 : 4))); }
      kind = fsym2(f, enc, kind, p->cd + PG_PA + (eq * 6 + far) * 4 + t->pk, p->cd + PG_PB + (up ? t->kp[c] : 15) * 16 + (c ? t->kc[c - 1] : 15));
      if (kind == PK_LIT) {
        for (int ch = 0; ch < bpp; ch++) px_byte(p, f, z, enc, 1, 1 + (size_t)c * (size_t)bpp + (size_t)ch, ch);
        if (t->usecache) { const u64 nv = pxv(U + q, bpp); t->cache[pxh(nv)] = nv; t->cvalid[pxh(nv)] = 1; }
        t->kc[c] = PK_LIT; t->pk = 0;
        continue;
      }
      if (kind <= PK_NE) {
        if ((kind == PK_W && !c) || (kind != PK_W && !up) || (kind == PK_NW && !c) || (kind == PK_NE && c + 1 >= w)) { z->bad = 1; return 0; }
        if (!enc) memcpy(U + q, U + q - (kind == PK_W ? (size_t)bpp : (kind == PK_N ? p->stride : (kind == PK_NW ? p->stride + (size_t)bpp : p->stride - (size_t)bpp))), (size_t)bpp);
        t->pk = 1;
      } else if (kind == PK_CACHE) {
        const u32 hw = c ? pxh(vw) + 1 : 0, hn = up ? pxh(vn) + 1 : 0, h = (hw * 0x9E3779B1u) ^ (hn * 0x85EBCA6Bu);
        const int hi = fsym1(f, enc, enc ? (int)(pxh(v) >> 4) : 0, p->cd + PG_TH + (h >> 20));
        const int lo = fsym1(f, enc, enc ? (int)(pxh(v) & 15) : 0, p->cd + PG_TLO + (((h >> 16) ^ ((u32)hi * 0x1F3Bu)) & 0xFFFF));
        if (!t->usecache || !t->cvalid[hi * 16 + lo]) { z->bad = 1; return 0; }
        if (!enc) { const u64 cv = t->cache[hi * 16 + lo]; for (int k = 0; k < bpp; k++) U[q + (size_t)k] = (u8)(cv >> (8 * k)); }
        t->pk = 2;
      } else if (kind <= PK_NEW) {
        if (kind == PK_NEW) {                     /* rows up and columns across; within a row the columns go leftwards */
          u32 dy = enc ? (dist + w / 2) / w : 0; i32 dx = enc ? (i32)dist - (i32)(dy * w) : 0;
          dy = fnum(f, enc, dy, p->cd + PG_LDY, p->bs + PG_FB);
          const u32 adx = fnum(f, enc, (u32)(dx < 0 ? -dx : dx), p->cd + PG_LDX + (dy < 3 ? dy : 3), p->bs + PG_FB + 640);
          const int neg = dy && adx ? fbit(f, enc, dx < 0, p->bs + PG_FB + 2560 + (dy < 3 ? dy : 3)) : 0;
          if (!enc) { const i64 dd = (i64)dy * (i64)w + (neg ? -(i64)adx : (i64)adx); dist = dd > 0 && dd <= (i64)pix ? (u32)dd : 0; }
        } else if (!enc) dist = t->rep[kind - PK_REP0];
        len = fnum(f, enc, len - 1, p->cd + PG_LLN + (kind == PK_NEW), p->bs + PG_FB + 1280 + (kind == PK_NEW) * 640) + 1;
        if (!dist || dist > pix || len > max) { z->bad = 1; return 0; }
        if (kind == PK_REP1) { t->rep[1] = t->rep[0]; t->rep[0] = dist; }
        else if (kind != PK_REP0) { if (kind == PK_NEW || t->rep[2] == dist) t->rep[2] = t->rep[1]; t->rep[1] = t->rep[0]; t->rep[0] = dist; }
        t->left = len; t->srcoff = flat_off(t, pix - dist, bpp); t->srccol = (u32)((pix - dist) % w);
        t->pk = 3;
      } else { z->bad = 1; return 0; }
    }
    if (t->left) {                                /* a pixel of a match */
      if (!enc) memcpy(U + q, U + t->srcoff, (size_t)bpp);
      t->srcoff += (size_t)bpp;
      if (++t->srccol == w) { t->srccol = 0; t->srcoff++; }
      t->left--;
    }
    t->kc[c] = (u8)kind;
    for (int ch = 0; ch < bpp; ch++) px_byte(p, f, z, enc, 0, 1 + (size_t)c * (size_t)bpp + (size_t)ch, ch);      /* the pixel model keeps track of pixels it did not code */
  }
  return !z->bad;
}

/* The rows y0..y1 of a band (or, for an interlaced image, every pass), coded as a drawing or plainly. reach is the first
   row a drawing's matches may copy from: y0, except when the packer tries a stripe of rows out, where it is the first row
   of the band, as it will be when the band is coded for real. */
FINL void pband_code(PBand *b, const int enc, const int flat, u32 y0, u32 y1, u32 reach)
{
  const Png *g = b->job->g; Coder *z = &b->z; PX px; PFlat fl; FS f; u32 cnt = 0;
  px.rowmem = NULL; fl.kmem = NULL; fl.head = NULL; fl.prev = NULL;
  const size_t skip = enc || b->job->old ? 0 : 1 + b->hl;
  if (!pcoder_init(z, enc, b->in + skip, enc ? 0 : b->il - skip, flat || g->ctype == 3 || g->depth < 8) || !px_init(&px, g, z, b->job->U, b->job->old, b->ycc, 0) || (flat && !flat_init(&fl, g, enc))) {
    pcoder_free(z); free(px.rowmem); if (flat) flat_free(&fl);
    b->state = BAND_NOMEM; return;
  }
  if (enc) { buf_put(&z->out, (u8)(flat | (b->ycc ? 16 : 0))); buf_write(&z->out, b->hdr.d, b->hdr.n); }
  pfs_open(&f, z, enc);
  if (!g->interlace) {
    const size_t rb = (size_t)(((u64)g->w * (u64)g->chans * (u64)g->depth + 7) / 8), npx = rb / (size_t)g->bpp;
    if (flat) flat_segment(&fl, (size_t)reach * (rb + 1), rb + 1, (u32)npx, y1 - reach);
    for (u32 y = y0; y < y1; y++) {
      px_row_begin(&px, (size_t)y * (rb + 1), rb, y > y0, y > y0 + 1, y);
      if (!(flat ? prow_flat(&px, &fl, &f, z, enc, y - reach) : prow_code(&px, &f, z, enc, &cnt))) break;
    }
  } else {
    PRow r;
    for (int more = prow_first(g, &r); more; more = prow_next(g, &r)) {
      if (flat && r.y == 0) flat_segment(&fl, r.pos, r.rb + 1, (u32)(r.rb / (size_t)g->bpp), r.ph);
      px_row_begin(&px, r.pos, r.rb, r.y > 0, r.y > 1, r.y);
      if (!(flat ? prow_flat(&px, &fl, &f, z, enc, r.y) : prow_code(&px, &f, z, enc, &cnt))) break;
    }
  }
  if (!z->bad && !z->out.fail) pfs_close(&f, z, enc);
  b->state = z->out.fail ? BAND_NOMEM : (z->bad ? BAND_BAD : BAND_OK);
  pcoder_free(z); free(px.rowmem); if (flat) flat_free(&fl);
}
static NOINL void pband_enc_plain(PBand *b, u32 y0, u32 y1) { pband_code(b, 1, 0, y0, y1, y0); }
static NOINL void pband_enc_flat(PBand *b, u32 y0, u32 y1, u32 reach) { pband_code(b, 1, 1, y0, y1, reach); }
static NOINL void pband_dec_plain(PBand *b) { pband_code(b, 0, 0, b->y0, b->y1, b->y0); }
static NOINL void pband_dec_flat(PBand *b) { pband_code(b, 0, 1, b->y0, b->y1, b->y0); }

/* ---------- PNG, max level: the pixel bytes as single-bit decisions ----------
   The same prediction as the fast level, but the miss is coded one binary decision at a time (is it zero; its sign; its
   bit length in unary; the bits below the leading one), each from sixteen estimates that are mixed as in the JPEG max
   level. The contexts are what the fast level uses (sizes of the misses around, energy, the byte before in the pixel,
   the linear prediction) plus what it cannot afford: the signed misses around and of the byte before; how far other
   predictions (left, above, the plane through three neighbours, a neighbour plus the step the byte before took from
   it) lie from the one used; the gradients between the neighbours; the brightness; and where the pixel sits in an
   8 x 8 grid, which matters for pictures that were JPEGs once.
   Palette images and low bit depths are coded bit by bit in the context of the bytes around. */
FINL void pxh16(u32 *h, const u32 *hb, int n, u32 dd) { for (int i = 0; i < n; i++) h[i] = hb[i] * 16u + dd; }
static void px_byte_max(PX *p, Coder *z, const size_t x, const int ch, const u32 col)
{
  u8 *U = p->U; const size_t q = p->pos0 + x; const int bpp = p->bpp, up = p->up, hasa = x > (size_t)bpp, enc = z->enc;
  const int hasd = up && x + (size_t)bpp <= p->rb;
  u32 hb[NI], h[NI];
  if (p->direct) {
    const u32 W = hasa ? U[q - bpp] : 256, N = up ? U[q - p->stride] : 256, NW = up && hasa ? U[q - p->stride - bpp] : 256, NE = hasd ? U[q - p->stride + bpp] : 256;
    const u32 WW = x > 2 * (size_t)bpp ? U[q - 2 * bpp] : 256, NN = p->up2 ? U[q - 2 * p->stride] : 256;
    int v = 1;
    hb[0] = H4(200, W, N, 0, 0); hb[1] = H4(201, W, NW, 0, 0); hb[2] = H4(202, N, NE, 0, 0); hb[3] = H4(203, W, N, NW, 0);
    hb[4] = H4(204, W, N, NE, 0); hb[5] = H4(205, W, WW, 0, 0); hb[6] = H4(206, N, NN, 0, 0); hb[7] = H4(207, W, 0, 0, 0);
    hb[8] = H4(208, N, 0, 0, 0); hb[9] = H4(209, W, N, NW, NE); hb[10] = H4(210, 0, 0, 0, 0);
    for (int bit = 7; bit >= 0; bit--) {
      for (int i = 0; i < 11; i++) h[i] = hb[i] * 256u + (u32)v;
      v = v * 2 + code(z, enc ? (U[q] >> bit) & 1 : 0, h, 11, 600 + (7 - bit), 1000 + (7 - bit) * 16 + (W == N) + 2 * (W == NW) + 4 * (N == NE) + 8 * (N == NW), 1000 + (7 - bit), 4);
    }
    if (!enc) U[q] = (u8)v;
    return;
  }
  const int a = hasa ? U[q - bpp] : -1, b = up ? U[q - p->stride] : -1, c = up && hasa ? U[q - p->stride - bpp] : -1;
  const int d = hasd ? U[q - p->stride + bpp] : b;
  int P, en = 0;
  if (a < 0) P = b < 0 ? 0 : b;
  else if (b < 0) P = a;
  else { const int mx = a > b ? a : b, mn = a < b ? a : b; P = c >= mx ? mn : (c <= mn ? mx : a + b - c); }
  const int Ps = P, s = p->src[ch];
  if (s >= 0) { P += p->m[s]; P = P < 0 ? 0 : (P > 255 ? 255 : P); }
  if (b >= 0) { en = iabs(b - d); if (c >= 0) en += iabs(a - c) + iabs(b - c); }
  const int eq = PEQ[en], e8 = PE8[en];
  const int ea = hasa ? p->ec[x - bpp] : 0, eb = up ? p->ep[x] : 0, enw = up && hasa ? p->ep[x - bpp] : 0, ene = hasd ? p->ep[x + bpp] : 0;
  const int rw = hasa ? p->rc[x - bpp] : 0, rn = up ? p->rp[x] : 0, rnw = up && hasa ? p->rp[x - bpp] : 0, rne = hasd ? p->rp[x + bpp] : 0;
  const int rww = x > 2 * (size_t)bpp ? p->rc[x - 2 * bpp] : 0;
  const int rv = s >= 0 ? p->rc[x - ch + s] : 0, ev = s >= 0 ? p->ec[x - ch + s] : 0;
  const int s2 = s >= 0 ? p->src[s] : -1, rv2 = s2 >= 0 ? p->rc[x - ch + s2] : 0;
  /* other predictions, as distances from the one used */
  const int A = a < 0 ? P : a, B = b < 0 ? P : b, C = c < 0 ? (a < 0 ? B : A) : c, D = b < 0 ? P : d;
  const int aa = x > 2 * (size_t)bpp ? U[q - 2 * bpp] : A, bb = p->up2 ? U[q - 2 * p->stride] : B;
  const int dA = A - P, dB = B - P, dPl = A + B - C - P, dNE = D - P, dG = 2 * A - aa - P, dV = 2 * B - bb - P;
  int altW = 0, altN = 0, altNW = 0, altNE = 0;
  if (s >= 0) {                                   /* a neighbour plus the step the byte before took from its own neighbour there */
    const int cx = U[q - ch + s];
    if (hasa) altW = a + cx - U[q - bpp - ch + s] - P;
    if (up) altN = b + cx - U[q - p->stride - ch + s] - P;
    if (up && hasa) altNW = c + cx - U[q - p->stride - bpp - ch + s] - P;
    if (hasd) altNE = d + cx - U[q - p->stride + bpp - ch + s] - P;
  }
  PLin *lin = &p->lin[ch];
  const int lq = pq(plin_predict(p, lin, x, ch) - P);
  const u32 cc = (u32)ch;
  hb[0] = H4(100, cc, (u32)ea, (u32)eb, 0);
  hb[1] = H4(101, cc, (u32)eq, (u32)ev, 0);
  hb[2] = H4(102, cc, (u32)pq(rv), (u32)pq(rw), (u32)pq(rn));
  hb[3] = H4(103, cc, (u32)pq(dA), (u32)pq(dB), 0);
  hb[4] = H4(104, cc, (u32)pq(dPl), (u32)pq(dNE), 0);
  hb[5] = s >= 0 ? H4(105, cc, (u32)pq(altW), (u32)pq(altN), 0) : H4(105, cc, (u32)pq(dG), (u32)pq(dV), 16);
  hb[6] = H4(106, cc, (u32)lq, (u32)pq(rv), (u32)pq(rw + rn));
  hb[7] = s >= 0 ? H4(107, cc, (u32)lq, (u32)pq(altW), (u32)pq(altN)) : H4(107, cc, (u32)lq, (u32)pq(dA), (u32)pq(dB));
  hb[8] = H4(108, cc, (u32)pq(rv), (u32)ev, (u32)pq(rv2));
  hb[9] = H4(109, cc, (u32)lq, (u32)e8, (u32)pq(dPl));
  hb[10] = s >= 0 ? H4(110, cc, (u32)pq(altNW), (u32)pq(altNE), (u32)imin(ev, 3)) : H4(110, cc, (u32)pq(dG), (u32)pq(dV), (u32)imin(ev, 3));
  hb[11] = H4(111, cc, (u32)pq(rnw), (u32)pq(rne), (u32)pq(rww));
  hb[12] = H4(112, cc, (u32)pq(A - B), (u32)pq(B - C), (u32)pq(D - B));
  hb[13] = H4(113, cc, (u32)(P >> 3), (u32)e8, 0);
  hb[14] = H4(114, cc, (col & 7) == 0, (p->row & 7) == 0, (u32)e8);
  hb[15] = H4(115, cc, (u32)enw, (u32)ene, (u32)imin(ea, 3));
  const int chs = ch < 8 ? ch : 7, s2c = chs * 16 + imin(ea, 3) * 4 + imin(eb, 3), ac = chs * 16 + imin(ev, 15);
  int r = 0, am = 0, neg = 0;
  if (enc) { r = (i8)(u8)(U[q] - P); am = iabs(r); }
#define PXD(dd, y, sl, cat) (pxh16(h, hb, 16, (dd)), code(z, (y), h, 16, (sl) * 64 + chs * 8 + e8, (sl) * 128 + s2c, (sl) * 128 + ac, (cat)))
  if (PXD(0u, am != 0, 0, 0)) {
    neg = PXD(1u, r < 0, 1, 1);
    const int eam = bitlen((u32)am);
    int e = 1, mv = 1;
    for (; e < 8; e++) if (!PXD(1u + (u32)e, eam > e, 1 + imin(e, 5), 2)) break;
    for (int bp = e - 2; bp >= 0; bp--) {         /* the bits below the leading one */
      int pre = mv;
      while (pre >= 8) pre >>= 1;
      /* where two other predictions sit relative to this bit's threshold, on the miss's side of the prediction */
      const int t1 = neg ? -(s >= 0 ? altW : dA) : (s >= 0 ? altW : dA), t2 = neg ? -(s >= 0 ? altN : dB) : (s >= 0 ? altN : dB), thr = (mv << (bp + 1)) + (1 << bp);
      int q1 = ((t1 - thr) * 4) >> bp, q2 = ((t2 - thr) * 4) >> bp;
      q1 = q1 > 8 ? 8 : (q1 < -8 ? -8 : q1); q2 = q2 > 8 ? 8 : (q2 < -8 ? -8 : q2);
      h[0] = H4(120, cc, (u32)(e * 16 + bp), (u32)pre, 0);
      h[1] = H4(121, cc, (u32)(e * 16 + bp), (u32)pre, (u32)e8);
      h[2] = H4(122, cc, (u32)(e * 16 + bp), (u32)pre, (u32)(neg + 2 * imin(ev, 7)));
      h[3] = H4(123, cc, (u32)(e * 16 + bp), (u32)pre, (u32)(imin(ea, 7) * 8 + imin(eb, 7)));
      h[4] = H4(124, cc, (u32)imin(bp, 5), (u32)(q1 + 8), (u32)imin(e, 6));
      h[5] = H4(125, cc, (u32)imin(bp, 5), (u32)(q2 + 8), (u32)imin(e, 6));
      h[6] = H4(126, cc, (u32)imin(bp, 5), (u32)(q1 + 8), (u32)(q2 + 8));
      mv = mv * 2 + code(z, (am >> bp) & 1, h, 7, 448 + e * 8 + imin(bp, 7), 896 + e * 8 + imin(bp, 7), 896 + e * 8 + imin(bp, 7), 3);
    }
    if (!enc) U[q] = (u8)(P + (neg ? -mv : mv));
  } else if (!enc) U[q] = (u8)P;
#undef PXD
  plin_learn(p, lin, x, ch, U[q]);
  r = (i8)(u8)(U[q] - P);
  p->ec[x] = PRC[iabs(r)]; p->rc[x] = (i8)r; p->m[ch] = (i16)(U[q] - Ps);
}
/* ---------- PNG, max level: the second model ----------
   As the first (above), with two changes. The miss is measured from a fitted linear prediction (see pfit_learn) in
   place of the median one: a prediction whose weights are the least-squares fit to all that the band has shown so far
   lies closer to the byte, on average, than one that follows only the last few pixels. The median prediction and the
   adaptive linear one stay, as contexts: how far each lies from the fitted one. And the sixteen contexts are chosen
   anew, since some of the first model's say little once the miss is measured this way: among the new ones are a finer
   measure of how large the misses around were, and which of six neighbours lie above the prediction. */
static void px_byte_max2(PX *p, Coder *z, const size_t x, const int ch, const u32 col)
{
  if (p->direct) { px_byte_max(p, z, x, ch, col); return; }
  u8 *U = p->U; const size_t q = p->pos0 + x; const int bpp = p->bpp, up = p->up, hasa = x > (size_t)bpp, enc = z->enc;
  const int hasd = up && x + (size_t)bpp <= p->rb;
  u32 hb[NI], h[NI];
  const int st = (int)p->stride;
  const int a = hasa ? U[q - bpp] : -1, b = up ? U[q - st] : -1, c = up && hasa ? U[q - st - bpp] : -1;
  const int d = hasd ? U[q - st + bpp] : b;
  int Pm, en = 0;
  if (a < 0) Pm = b < 0 ? 0 : b;
  else if (b < 0) Pm = a;
  else { const int mx = a > b ? a : b, mn = a < b ? a : b; Pm = c >= mx ? mn : (c <= mn ? mx : a + b - c); }
  const int Ps = Pm, s = p->src[ch];
  if (s >= 0) { Pm += p->m[s]; Pm = Pm < 0 ? 0 : (Pm > 255 ? 255 : Pm); }
  if (b >= 0) { en = iabs(b - d); if (c >= 0) en += iabs(a - c) + iabs(b - c); }
  const int e8 = PE8[en];
  const int ea = hasa ? p->ec[x - bpp] : 0, eb = up ? p->ep[x] : 0;
  const int rw = hasa ? p->rc[x - bpp] : 0, rn = up ? p->rp[x] : 0, rnw = up && hasa ? p->rp[x - bpp] : 0, rne = hasd ? p->rp[x + bpp] : 0;
  const int rww = x > 2 * (size_t)bpp ? p->rc[x - 2 * bpp] : 0;
  const int rv = s >= 0 ? p->rc[x - ch + s] : 0, ev = s >= 0 ? p->ec[x - ch + s] : 0;
  const int s2 = s >= 0 ? p->src[s] : -1, rv2 = s2 >= 0 ? p->rc[x - ch + s2] : 0;
  /* the adaptive linear prediction */
  PLin *lin = &p->lin[ch];
  const int L = plin_predict(p, lin, x, ch);
  /* the fitted prediction: what the miss is measured from */
  /* A decoded JPEG (see "pictures that were JPEGs") is made of 8 x 8 blocks of brightness, and its colour planes were
     doubled in size: brightness behaves differently in a block's first column and first row, and a colour value depends on
     which of the four places of its 2 x 2 group it has. Each such class has its own fit and its own contexts. */
  int jc = 0;
  if (p->ycc && ch < 3) {
    const u32 gc = col + 8 - (u32)p->gx, gr = p->row + 8 - (u32)p->gy;
    jc = ch ? (int)(gc & 1) + 2 * (int)(gr & 1) : ((gc & 7) == 0) + 2 * ((gr & 7) == 0);
  }
  PFit *ft = &p->fit[jc ? 3 + 3 * ch + jc : ch];        /* 0..3 the bytes of the pixel, 4..12 the other classes of the three planes */
  int F, Fit;
  {
    const int bA = hasa ? U[q - bpp] : (up ? U[q - st] : 0);
    const int hasaa = x > 2 * (size_t)bpp, hasaaa = x > 3 * (size_t)bpp, hase = x + (size_t)bpp <= p->rb, hasee = x + 2 * (size_t)bpp <= p->rb, up2 = p->up2;
    int n = 10; i32 *X = ft->x;
    X[0] = (up ? U[q - st] : bA) - bA;                                  /* above, above-left, above-right */
    X[1] = (up && hasa ? U[q - st - bpp] : bA) - bA;
    X[2] = (up && hase ? U[q - st + bpp] : bA) - bA;
    X[3] = (hasaa ? U[q - 2 * bpp] : bA) - bA;                          /* two to the left, two above */
    X[4] = (up2 ? U[q - 2 * st] : bA) - bA;
    X[5] = (up && hasee ? U[q - st + 2 * bpp] : bA) - bA;               /* above and two to either side */
    X[6] = (up && hasaa ? U[q - st - 2 * bpp] : bA) - bA;
    X[7] = (up2 && hase ? U[q - 2 * st + bpp] : bA) - bA;               /* two above and one to either side */
    X[8] = (up2 && hasa ? U[q - 2 * st - bpp] : bA) - bA;
    X[9] = (hasaaa ? U[q - 3 * bpp] : bA) - bA;                         /* three to the left */
    for (int k = s, m = 0; k >= 0 && m < 2; k = p->src[k], m++) {       /* the byte leaned on, and the one that leans on */
      const int o = k - ch;
      const int ca = hasa ? U[q - bpp + o] : (up ? U[q - st + o] : 0);
      X[n++] = U[q + o] - ca; X[n++] = (up ? U[q - st + o] : ca) - ca; X[n++] = (up && hasa ? U[q - st - bpp + o] : ca) - ca; X[n++] = (hasd ? U[q - st + bpp + o] : (up ? U[q - st + o] : ca)) - ca;
      X[n++] = (x > 2 * (size_t)bpp ? U[q - 2 * bpp + o] : ca) - ca;
    }
    if (!ft->n) {                                 /* first use: start from the plane through three neighbours, or the step of the byte before */
      ft->n = n;
      if (s >= 0) ft->w0[10] = 65536; else { ft->w0[0] = 65536; ft->w0[1] = -65536; }
      for (int i = 0; i < n; i++) ft->w[i] = ft->w0[i];
    }
    ft->base = bA;
    Fit = pfit_predict(ft);
  }
  /* what the miss is measured from: the fitted prediction, unless the median one has been twice as close on the bytes around */
  const int sm = 2 * (hasa ? p->am[x - bpp] : 0) + (up ? 2 * p->amp[x] : 0) + (up && hasa ? p->amp[x - bpp] : 0) + (hasd ? p->amp[x + bpp] : 0);
  const int sf = 2 * (hasa ? p->af[x - bpp] : 0) + (up ? 2 * p->afp[x] : 0) + (up && hasa ? p->afp[x - bpp] : 0) + (hasd ? p->afp[x + bpp] : 0);
  const int usem = 2 * sm < sf;
  F = usem ? Pm : Fit;
  const int Oth = usem ? Fit : Pm;
  /* other predictions, as distances from the one used */
  const int A = a < 0 ? F : a, B = b < 0 ? F : b, C = c < 0 ? (a < 0 ? B : A) : c, D = b < 0 ? F : d;
  const int aa = x > 2 * (size_t)bpp ? U[q - 2 * bpp] : A, bb = p->up2 ? U[q - 2 * st] : B;
  const int dA = A - F, dB = B - F, dPl = A + B - C - F, dNE = D - F, dG = 2 * A - aa - F, dV = 2 * B - bb - F;
  const int dM = Oth - F, dL = L - F;
  int altW = 0, altN = 0, altNW = 0, altNE = 0;
  if (s >= 0) {                                   /* a neighbour plus the step the byte before took from its own neighbour there */
    const int cx = U[q - ch + s];
    if (hasa) altW = a + cx - U[q - bpp - ch + s] - F;
    if (up) altN = b + cx - U[q - st - ch + s] - F;
    if (up && hasa) altNW = c + cx - U[q - st - bpp - ch + s] - F;
    if (hasd) altNE = d + cx - U[q - st + bpp - ch + s] - F;
  }
  const int ql = pq(dL), qm = pq(dM);
  const u32 cc = (u32)(ch + 8 * jc);
  const u32 gcol = p->ycc ? col + 8 - (u32)p->gx : col, grow = p->ycc ? p->row + 8 - (u32)p->gy : p->row;
  const int u1 = 2 * iabs(rw) + 2 * iabs(rn) + iabs(rnw) + iabs(rne);       /* how large the misses around were */
  hb[0] = H4(100, cc, (u32)ea, (u32)eb, 0);
  hb[1] = H4(101, cc, (u32)PEQ[u1 > 767 ? 767 : u1], (u32)pq(rw + rn), 0);
  hb[2] = H4(102, cc, (u32)pq(rv), (u32)pq(rw), (u32)pq(rn));
  hb[3] = H4(103, cc, (u32)pq(dA), (u32)pq(dB), 0);
  hb[4] = H4(104, cc, (u32)pq(dPl), (u32)pq(dNE), 0);
  hb[5] = s >= 0 ? H4(105, cc, (u32)pq(altW), (u32)pq(altN), 0) : H4(105, cc, (u32)pq(dG), (u32)pq(dV), 16);
  hb[6] = H4(106, cc, (u32)ql, (u32)pq(rv), (u32)pq(rw + rn));
  hb[7] = s >= 0 ? H4(107, cc, (u32)ql, (u32)pq(altW), (u32)pq(altN)) : H4(107, cc, (u32)ql, (u32)pq(dA), (u32)pq(dB));
  hb[8] = H4(108, cc, (u32)pq(rv), (u32)ev, (u32)pq(rv2));
  hb[9] = H4(109, cc, (u32)((a > F) + 2 * (b > F) + 4 * (c > F) + 8 * (d > F) + 16 * (aa > F) + 32 * (bb > F)), (u32)(e8 >> 1), 0);      /* which neighbours lie above the prediction */
  hb[10] = s >= 0 ? H4(110, cc, (u32)pq(altNW), (u32)pq(altNE), (u32)imin(ev, 3)) : H4(110, cc, (u32)pq(dG), (u32)pq(dV), (u32)imin(ev, 3));
  hb[11] = H4(111, cc, (u32)pq(rnw), (u32)pq(rne), (u32)pq(rww));
  hb[12] = H4(112, cc, (u32)pq(A - B), (u32)pq(B - C), (u32)pq(D - B));
  hb[13] = H4(113, cc, (u32)(F >> 3), (u32)e8, 0);
  hb[14] = H4(114, cc, (gcol & 7) == 0, (grow & 7) == 0, (u32)e8);
  hb[15] = H4(115, cc, (u32)qm, (u32)pq(rv), (u32)pq(rw + rn));
  const int chs = ch < 8 ? ch : 7, s2c = usem * 1024 + chs * 16 + imin(ea, 3) * 4 + imin(eb, 3), ac = chs * 16 + imin(ev, 15);
  int r = 0, am = 0, neg = 0;
  if (enc) { r = (i8)(u8)(U[q] - F); am = iabs(r); }
#define PXD(dd, y, sl, cat) (pxh16(h, hb, 16, (dd)), code(z, (y), h, 16, (sl) * 64 + chs * 8 + e8, (sl) * 128 + s2c, (sl) * 128 + ac, (cat)))
  if (PXD(0u, am != 0, 0, 0)) {
    neg = PXD(1u, r < 0, 1, 1);
    const int eam = bitlen((u32)am);
    int e = 1, mv = 1;
    for (; e < 8; e++) if (!PXD(1u + (u32)e, eam > e, 1 + imin(e, 5), 2)) break;
    for (int bp = e - 2; bp >= 0; bp--) {         /* the bits below the leading one */
      int pre = mv;
      while (pre >= 8) pre >>= 1;
      /* where two other predictions sit relative to this bit's threshold, on the miss's side of the prediction */
      const int o1 = s >= 0 ? altW : dA, o2 = s >= 0 ? altN : dB;
      const int t1 = neg ? -o1 : o1, t2 = neg ? -o2 : o2, thr = (mv << (bp + 1)) + (1 << bp);
      int q1 = ((t1 - thr) * 4) >> bp, q2 = ((t2 - thr) * 4) >> bp;
      q1 = q1 > 8 ? 8 : (q1 < -8 ? -8 : q1); q2 = q2 > 8 ? 8 : (q2 < -8 ? -8 : q2);
      h[0] = H4(120, cc, (u32)(e * 16 + bp), (u32)pre, 0);
      h[1] = H4(121, cc, (u32)(e * 16 + bp), (u32)pre, (u32)e8);
      h[2] = H4(122, cc, (u32)(e * 16 + bp), (u32)pre, (u32)(neg + 2 * imin(ev, 7)));
      h[3] = H4(123, cc, (u32)(e * 16 + bp), (u32)pre, (u32)(imin(ea, 7) * 8 + imin(eb, 7)));
      h[4] = H4(124, cc, (u32)imin(bp, 5), (u32)(q1 + 8), (u32)imin(e, 6));
      h[5] = H4(125, cc, (u32)imin(bp, 5), (u32)(q2 + 8), (u32)imin(e, 6));
      h[6] = H4(126, cc, (u32)imin(bp, 5), (u32)(q1 + 8), (u32)(q2 + 8));
      mv = mv * 2 + code(z, (am >> bp) & 1, h, 7, 448 + e * 8 + imin(bp, 7), 896 + e * 8 + imin(bp, 7), 896 + e * 8 + imin(bp, 7), 3);
    }
    if (!enc) U[q] = (u8)(F + (neg ? -mv : mv));
  } else if (!enc) U[q] = (u8)F;
#undef PXD
  plin_learn(p, lin, x, ch, U[q]);
  pfit_learn(ft, (int)U[q] - ft->base);
  p->am[x] = (u8)iabs((int)U[q] - Pm); p->af[x] = (u8)iabs((int)U[q] - Fit);
  r = (i8)(u8)(U[q] - F);
  p->ec[x] = PRC[iabs(r)]; p->rc[x] = (i8)r; p->m[ch] = (i16)(U[q] - Ps);
}
static int prow_max(PX *p, Coder *z, const int second)
{
  u8 *U = p->U; const int bpp = p->bpp, enc = z->enc; u32 h[NI];
  const u32 pf = p->up ? U[p->pos0 - p->stride] : 5;
  int v = 1;
  for (int bit = 2; bit >= 0; bit--) {            /* the filter byte */
    h[0] = H4(130, pf, (u32)v, 0, 0); h[1] = H4(131, (u32)v, 0, 0, 0);
    v = v * 2 + code(z, enc ? (U[p->pos0] >> bit) & 1 : 0, h, 2, 1020, 2040, 2040, 5);
  }
  if (!enc) { if (v - 8 > 4) { z->bad = 1; return 0; } U[p->pos0] = (u8)(v - 8); }
  u32 col = 0;
  for (size_t x = 1; x <= p->rb; x += (size_t)bpp, col++)
    for (int ch = 0; ch < bpp; ch++) { if (second) px_byte_max2(p, z, x + (size_t)ch, ch, col); else px_byte_max(p, z, x + (size_t)ch, ch, col); }
  return 1;
}
static NOINL void pband_code_max(PBand *b, const int enc, const int second, u32 y0, u32 y1)
{
  const Png *g = b->job->g; Coder *z = &b->z; PX px;
  px.rowmem = NULL;
  const size_t skip = enc ? 0 : 1 + b->hl;
  int ok = coder_init_n(z, IMGPACK_MAX, enc, b->in + skip, enc ? 0 : b->il - skip, 16, 12) && px_init(&px, g, z, b->job->U, 0, b->ycc, second);
  if (ok) {
    if (enc) { buf_put(&z->out, (u8)((second ? 3 : 2) | (b->ycc ? 16 : 0))); buf_write(&z->out, b->hdr.d, b->hdr.n); }
    if (!g->interlace) {
      const size_t rb = (size_t)(((u64)g->w * (u64)g->chans * (u64)g->depth + 7) / 8);
      for (u32 y = y0; y < y1 && !z->bad; y++) { px_row_begin(&px, (size_t)y * (rb + 1), rb, y > y0, y > y0 + 1, y); prow_max(&px, z, second); }
    } else {
      PRow r;
      for (int more = prow_first(g, &r); more && !z->bad; more = prow_next(g, &r)) { px_row_begin(&px, r.pos, r.rb, r.y > 0, r.y > 1, r.y); prow_max(&px, z, second); }
    }
    if (enc) for (int i = 0; i < 4; i++) { buf_put(&z->out, (u8)(z->x1 >> 24)); z->x1 <<= 8; }
  }
  b->state = !ok || z->out.fail ? BAND_NOMEM : (z->bad ? BAND_BAD : BAND_OK);
  free(z->tab); free(z->mw); free(z->mw2); free(z->mf); free(z->apm); free(z->apm2); free(px.rowmem);
  z->tab = NULL; z->mw = z->mw2 = z->mf = NULL; z->apm = z->apm2 = NULL;
}

int imgpack_debug_png_flat = -1;          /* test hook: 0 or 1 makes the packer code every band plainly or as a drawing */

/* Max level, packing a band in which much repeats: it has been coded already; code it bit by bit as well, with each of
   the two models from the one given on (the first does better on flat colour and sharp edges), and keep the smallest
   result. */
static void pband_max_or(PBand *b, const int from)
{
#ifdef IMGPACK_STATS
  double cost[NCAT]; unsigned cnt[NCAT];
  memset(cost, 0, sizeof cost); memset(cnt, 0, sizeof cnt);
#endif
#ifdef IMGPACK_STATS
  memcpy(cost, b->z.cost, sizeof cost); memcpy(cnt, b->z.cnt, sizeof cnt);
#endif
  for (int second = from; second < 2; second++) {
    Buf first = b->z.out;
    memset(&b->z.out, 0, sizeof(Buf));
    pband_code_max(b, 1, second, b->y0, b->y1);
    if (b->state != BAND_OK || b->z.out.n >= first.n) { free(b->z.out.d); b->z.out = first; b->state = BAND_OK; }
    else {
      free(first.d);
#ifdef IMGPACK_STATS
      memcpy(cost, b->z.cost, sizeof cost); memcpy(cnt, b->z.cnt, sizeof cnt);
#endif
    }
  }
#ifdef IMGPACK_STATS
  memcpy(b->z.cost, cost, sizeof cost); memcpy(b->z.cnt, cnt, sizeof cnt);      /* of the coder whose result was kept */
#endif
}

/* How much of a block of rows repeats, judged on nt stripes of tn rows that start at the rows ts (on all of its rows if
   nt is 0): the share of their pixels that equal the one on their left or the one above, or that begin four pixels which
   the block held before, however far back. For the last, a table remembers where the four pixels that begin at every
   fourth pixel of the block were last seen, so one such repeat in four is found, and each one found counts fourfold. */
#define PREP_BITS 18
FINL u32 hash4v(u64 a, u64 b, u64 c, u64 d)
{
  return (u32)(((a * 0x9E3779B97F4A7C15ull) ^ (b * 0xC2B2AE3D27D4EB4Full) ^ (c * 0x165667B19E3779F9ull) ^ (d * 0xD6E8FEB86659FD93ull)) >> (64 - PREP_BITS));
}
static void prows_repeats(const u8 *U, size_t pos, size_t rb, u32 rows, int bpp, const u32 *ts, int nt, u32 tn, u64 *rep, u64 *tot)
{
  const size_t stride = rb + 1, one = (size_t)bpp, four = 4 * one;
  if (rb < 2 * four) return;
  const size_t npos = rb / one - 3;               /* the places in a row where four pixels begin */
  u32 *tab = (u32 *)malloc(sizeof(u32) << PREP_BITS);       /* without it only the neighbours are counted */
  if (tab) memset(tab, 0xFF, sizeof(u32) << PREP_BITS);
  u64 near = 0, far = 0, n = 0;
  for (u32 y = 0; y < rows; y++) {
    const u8 *r = U + pos + (size_t)y * stride + 1;
    const u32 off = (u32)((size_t)(r - U) - pos);
    int test = nt == 0;
    for (int k = 0; k < nt; k++) if (y >= ts[k] && y - ts[k] < tn) test = 1;
    if (test && y > 0) {
      u64 v0 = 0, v1 = pxv(r, bpp), v2 = pxv(r + one, bpp), v3 = pxv(r + 2 * one, bpp), left = 0;
      for (size_t c = 0; c < npos; c++) {
        const u8 *p = r + c * one;
        u32 h = 0; int hashed = 0;
        v0 = v1; v1 = v2; v2 = v3; v3 = pxv(p + 3 * one, bpp);
        if (c) {
          if (v0 == left || v0 == pxv(p - stride, bpp)) near++;
          else if (tab) {
            h = hash4v(v0, v1, v2, v3); hashed = 1;
            const u32 at = tab[h];
            if (at != 0xFFFFFFFFu && !memcmp(U + pos + at, p, four)) far++;
          }
          n++;
        }
        if (tab && !(c & 3)) { if (!hashed) h = hash4v(v0, v1, v2, v3); tab[h] = off + (u32)(c * one); }
        left = v0;
      }
    } else if (tab) {
      for (size_t c = 0; c < npos; c += 4) {
        const u8 *p = r + c * one;
        tab[hash4v(pxv(p, bpp), pxv(p + one, bpp), pxv(p + 2 * one, bpp), pxv(p + 3 * one, bpp))] = off + (u32)(c * one);
      }
    }
  }
  free(tab);
  const u64 found = near + 4 * far;
  *rep += found < n ? found : n; *tot += n;
}

/* Packing a band. Where few pixels repeat it is a photograph and is coded plainly (at the max level bit by bit, with the
   second model). Otherwise the plain way and the drawing are tried, on three stripes of rows if the band is large, and
   the band is coded the way that came out smaller; the max level then codes it bit by bit as well, with each of its two
   models, and keeps the smallest of the three. */
#define PTRIAL_ROWS 24                        /* rows in a stripe that a trial codes */
/* How much of the band repeats: rep of tot pixels looked at; and the stripes of rows a trial would use (small: the band is
   too small for stripes, a trial codes all of it). */
static void pband_repeats(const PBand *b, u64 *rep, u64 *tot, u32 *ts, int *small)
{
  const Png *g = b->job->g; const u32 rows = b->y1 - b->y0, sr = PTRIAL_ROWS;
  const size_t rb = (size_t)(((u64)g->w * (u64)g->chans * (u64)g->depth + 7) / 8);
  *small = g->interlace || rows <= 4 * sr; *rep = *tot = 0;
  for (int k = 0; k < 3; k++) ts[k] = *small ? 0 : (u32)((u64)(rows - sr) * (u32)k / 2);
  if (g->interlace) {
    PRow r;
    for (int more = prow_first(g, &r); more; more = prow_next(g, &r)) if (r.y == 0) prows_repeats(b->job->U, r.pos, r.rb, r.ph, g->bpp, NULL, 0, 0, rep, tot);
  } else prows_repeats(b->job->U, (size_t)b->y0 * (rb + 1), rb, rows, g->bpp, ts, *small ? 0 : 3, sr, rep, tot);
}
static void pband_enc_how(PBand *b, const u64 rep, const u64 tot, const u32 *ts, const int small)
{
  int flat = imgpack_debug_png_flat, photo = 0;
  if (flat < 0) {
    const u32 sr = PTRIAL_ROWS;
    size_t sp = 0, sf = 0;
    if (tot >= 1024 && rep * 5 < tot * 2) { flat = 0; photo = 1; }
    else if (small) {                             /* the trial is the real thing */
      pband_enc_plain(b, b->y0, b->y1);
      if (b->state != BAND_OK) return;
      Buf plain = b->z.out; memset(&b->z.out, 0, sizeof(Buf));
      pband_enc_flat(b, b->y0, b->y1, b->y0);
      if (b->state != BAND_OK || b->z.out.n >= plain.n) { free(b->z.out.d); b->z.out = plain; b->state = BAND_OK; }
      else free(plain.d);
      if (b->job->level == IMGPACK_MAX) pband_max_or(b, 0);
      return;
    } else {
      for (int k = 0; k < 3; k++) {
        const u32 y = b->y0 + ts[k];
        pband_enc_plain(b, y, y + sr); sp += b->z.out.n; free(b->z.out.d); memset(&b->z.out, 0, sizeof(Buf));
        if (b->state != BAND_OK) return;
        pband_enc_flat(b, y, y + sr, b->y0); sf += b->z.out.n; free(b->z.out.d); memset(&b->z.out, 0, sizeof(Buf));
        if (b->state != BAND_OK) return;
      }
      flat = sf < sp;
    }
  }
  if (flat) { pband_enc_flat(b, b->y0, b->y1, b->y0); if (b->state == BAND_OK && b->job->level == IMGPACK_MAX) pband_max_or(b, 0); }
  else if (b->job->level == IMGPACK_MAX) {         /* a photograph: the second model; other bands: the smaller of the two */
    pband_code_max(b, 1, photo, b->y0, b->y1);
    if (!photo && b->state == BAND_OK) pband_max_or(b, 1);
  } else pband_enc_plain(b, b->y0, b->y1);
}
/* A band of a picture that was a JPEG is coded as the (Y, Cb, Cr) the pixels came from (see "pictures that were JPEGs"). */
static void pband_enc(PBand *b)
{
  const Png *g = b->job->g; u8 *keep = NULL; u64 rep, tot; u32 ts[3]; int small;
  pband_repeats(b, &rep, &tot, ts, &small);
  const size_t npix = (size_t)(b->y1 - b->y0) * g->w, lit = tot ? (size_t)((u64)npix * (tot - rep) / tot) : npix;      /* pixels that do not repeat, about */
  const int t = lit * 8 >= npix ? ycc_enc(g, b->job->U, b->y0, b->y1, &keep, &b->hdr, lit / 256) : 0;
  if (t < 0) { b->state = BAND_NOMEM; return; }
  b->ycc = t ? 1 + b->hdr.d[0] : 0;
  pband_enc_how(b, rep, tot, ts, small);
  if (t) {                                        /* the pixels as they were, for whatever reads them next */
    const size_t stride = (size_t)g->w * (size_t)g->bpp + 1;
    memcpy(b->job->U + (size_t)b->y0 * stride, keep, (size_t)(b->y1 - b->y0) * stride);
    free(keep); free(b->hdr.d); memset(&b->hdr, 0, sizeof b->hdr);
  }
}
static void pband_dec(PBand *b)
{
  if (b->job->old) { pband_dec_plain(b); return; }
  /* the first byte: 0 plain, 1 a drawing, 2 and 3 bit by bit with the first and the second model; 16 more for (Y, Cb, Cr) */
  const Png *g = b->job->g;
  if (b->il < 1 || (b->in[0] & 15) > 3 || b->in[0] > 19) { b->state = BAND_BAD; return; }
  const int how = b->in[0] & 15;
  if (b->in[0] >> 4) {
    if (g->depth != 8 || (g->ctype != 2 && g->ctype != 6) || g->interlace || !(b->hl = ycc_lists(b->in + 1, b->il - 1))) { b->state = BAND_BAD; return; }
    b->ycc = 1 + b->in[1];
  }
  if (how >= 2) pband_code_max(b, 0, how == 3, b->y0, b->y1);
  else if (how) pband_dec_flat(b);
  else pband_dec_plain(b);
  if (b->ycc && b->state == BAND_OK) b->state = ycc_dec(g, b->job->U, b->y0, b->y1, b->in + 1, b->hl);
}
static void pband_task(void *v) { PBand *b = (PBand *)v; if (b->enc) pband_enc(b); else pband_dec(b); }

/* ---------- PNG, mode B: the stream's own literals and matches ----------
   Token by token: a bit says literal or match. A literal byte goes through the pixel model. A match is its distance,
   first as one of eight likely ones (the last two used, one pixel, one row, a row minus or plus a pixel, two pixels,
   two rows) or as bit length plus raw bits, and then its length as a size class plus bits. Bytes inside a match are
   copied; the model is only told about them. The bytes of a stored block are literals without the bit. */
typedef struct {
  const Png *g; int enc, state, old;
  u8 *F, *U; size_t n;
  const ZBlk *blk; size_t nblk;
  u8 *tok; size_t tlen;                           /* packing: the tokens; unpacking: where they are written */
  const u8 *in; size_t il;
  Coder z;
} PTok;
typedef struct { PX px; PRow r; size_t x; int ch, more, ft; u8 *F; } PWalk;

/* The next byte in stream order: a filter byte or a byte of a row. coded 0: its filtered value is already known. */
FINL void pwalk_byte(PWalk *wk, const Png *g, FS *f, Coder *z, const int enc, const int coded)
{
  PX *p = &wk->px; u8 *U = p->U, *F = wk->F; const size_t q = p->pos0 + wk->x; const int bpp = p->bpp;
  if (wk->x == 0) {
    int ft;
    if (coded) ft = fsym1(f, enc, enc ? U[q] : 0, p->cd + PG_TF + (p->up ? imin(U[q - p->stride], 5) : 6));
    else ft = enc ? U[q] : F[q];
    if (ft > 4) { z->bad = 1; ft = 0; }
    if (!enc) { U[q] = (u8)ft; F[q] = (u8)ft; }
    wk->ft = ft; wk->x = 1; wk->ch = 0;
    return;
  }
  if (enc) px_byte(p, f, z, enc, coded, wk->x, wk->ch);
  else {
    const int hasa = wk->x > (size_t)bpp;
    const int a = hasa ? U[q - bpp] : 0, b = p->up ? U[q - p->stride] : 0, c = (p->up && hasa) ? U[q - p->stride - bpp] : 0;
    const int pr = png_fpred(wk->ft, a, b, c);
    if (coded) { px_byte(p, f, z, enc, 1, wk->x, wk->ch); F[q] = (u8)(U[q] - pr); }
    else { U[q] = (u8)(F[q] + pr); px_byte(p, f, z, enc, 0, wk->x, wk->ch); }
  }
  if (++wk->ch == bpp) wk->ch = 0;
  if (++wk->x > p->rb) {
    wk->more = prow_next(g, &wk->r);
    if (wk->more) px_row_begin(p, wk->r.pos, wk->r.rb, wk->r.y > 0, wk->r.y > 1, wk->r.y);
    wk->x = 0;
  }
}

FINL void pb_run(PTok *b, const int enc)
{
  const Png *g = b->g; Coder *z = &b->z; FS f; PWalk wk; u8 *F = b->F; const size_t n = b->n;
  wk.px.rowmem = NULL;
  if (!pcoder_init(z, enc, b->in, b->il, g->ctype == 3 || g->depth < 8) || !px_init(&wk.px, g, z, b->U, b->old, 0, 0)) { pcoder_free(z); free(wk.px.rowmem); b->state = BAND_NOMEM; return; }
  pfs_open(&f, z, enc);
  wk.more = prow_first(g, &wk.r); wk.x = 0; wk.ch = 0; wk.ft = 0; wk.F = F;
  px_row_begin(&wk.px, wk.r.pos, wk.r.rb, 0, 0, 0);
  size_t pos = 0; u32 cnt = 0, litrun = 0, last = 0, last2 = 0;
  u8 *tp = b->tok;
  for (size_t bi = 0; bi < b->nblk && !z->bad; bi++) {
    const ZBlk *k = &b->blk[bi];
    if (k->kind == ZK_STORED) {
      if (k->ntok > n - pos) { z->bad = 1; break; }
      for (u32 i = 0; i < k->ntok; i++, pos++) {
        if (!(cnt++ & 15) && !punit(z, &f, enc)) goto out;
        pwalk_byte(&wk, g, &f, z, enc, 1);
        if (!enc) *tp++ = 0; else tp++;
      }
      continue;
    }
    for (u32 t = 0; t < k->ntok && !z->bad; t++) {
      u32 len = 0, dist = 0;
      if (!(cnt++ & 15) && !punit(z, &f, enc)) goto out;
      if (enc) tp += tok_get(tp, &len, &dist);
      if (!fbit(&f, enc, len != 0, z->bs + PG_FL + (litrun < 15 ? litrun : 15))) {
        if (pos >= n) { z->bad = 1; break; }
        pwalk_byte(&wk, g, &f, z, enc, 1);
        if (!enc) *tp++ = 0;
        pos++; litrun++;
        continue;
      }
      const u32 st = (u32)wk.px.stride, bp = (u32)g->bpp;
      const u32 S[8] = { last, last2, bp, st, st - bp, st + bp, 2 * bp, 2 * st };
      int sa = 8;
      if (enc) for (int i = 7; i >= 0; i--) if (S[i] == dist) sa = i;
      sa = fsym1(&f, enc, sa, z->cd + PG_DA + (litrun < 3 ? litrun : 3));
      if (sa < 8) { if (!enc) dist = S[sa]; }
      else if (sa == 8) {
        const int nb = fsym1(&f, enc, enc ? bitlen(dist - 1) : 0, z->cd + PG_DB);
        u32 v = nb ? 1 : 0;
        for (int i = nb - 2; i >= 0; i--) v = v * 2 + (u32)fraw(&f, enc, enc ? (int)(((dist - 1) >> i) & 1) : 0);
        if (!enc) dist = v + 1;
      } else { z->bad = 1; break; }
      int lc = (int)len - 3, cls = enc ? (lc < 128 ? PRC[lc] : 13) : 0;
      cls = fsym1(&f, enc, cls, z->cd + PG_LEN + sa);
      if (cls > 13) { z->bad = 1; break; }
      if (PLN[cls]) lc = fextra(&f, enc, lc - PCB[cls], z->bs + PG_LX + cls * 40, PLN[cls], PCB[cls]);
      else if (!enc) lc = PCB[cls];
      if (!enc) {
        len = (u32)lc + 3;
        if (!dist || dist > pos || len > n - pos) { z->bad = 1; break; }
        tp += tok_put(tp, len, dist);
      }
      for (u32 i = 0; i < len; i++, pos++) {
        if (!enc) F[pos] = F[pos - dist];
        pwalk_byte(&wk, g, &f, z, enc, 0);
      }
      if (dist != last) { last2 = last; last = dist; }
      litrun = 0;
    }
  }
  if (!z->bad && pos != n) z->bad = 1;
  if (!z->bad && !z->out.fail) pfs_close(&f, z, enc);
out:
  if (!enc) b->tlen = (size_t)(tp - b->tok);
  b->state = z->out.fail ? BAND_NOMEM : (z->bad ? BAND_BAD : BAND_OK);
  pcoder_free(z); free(wk.px.rowmem);
}
static NOINL void pb_enc(PTok *b) { pb_run(b, 1); }
static NOINL void pb_dec(PTok *b) { pb_run(b, 0); }

/* ---------- PNG, mode C: all pixels, and the stream's tokens described against a search of the data ----------
   For a stream that zlib did not write. The pixels are coded as in mode A, so the unpacker knows every filtered byte
   before it reads a token. Both sides then run the same search at each token's start: the earlier places where the next
   bytes occur (hash chains over the last 32768 bytes; the six longest matches are kept), sorted longest match first. A token is then: literal or match (one bit, whose context is the longest match found here and whether
   the next byte would give a longer one, which is what a lazy compressor looks at); which place on the list (nearly
   always the first; a place not on the list is given as a plain distance); and whether the match runs as far as it
   can (nearly always; otherwise how much shorter). */
typedef struct { u32 pos; u16 len; } ZCand;
typedef struct { const u8 *F; size_t n, ins; u32 *h3, *p3, *h4, *p4, *hq, *hq3; } ZFind;     /* two hash chains, by the next three bytes and by the next four; hq, hq3: the last token that started with these four, or three, bytes */
FINL u32 zf_hash3(const u8 *p) { return (((u32)p[0] | ((u32)p[1] << 8) | ((u32)p[2] << 16)) * 2654435761u) >> 16; }
FINL u32 zf_hash4(const u8 *p) { return (rd_u32(p) * 2654435761u) >> 16; }
static int zfind_init(ZFind *f, const u8 *F, size_t n)
{
  f->F = F; f->n = n; f->ins = 0;
  f->h3 = (u32 *)calloc(65536, sizeof(u32)); f->p3 = (u32 *)calloc(32768, sizeof(u32));
  f->h4 = (u32 *)calloc(65536, sizeof(u32)); f->p4 = (u32 *)calloc(32768, sizeof(u32)); f->hq = (u32 *)calloc(65536, sizeof(u32)); f->hq3 = (u32 *)calloc(65536, sizeof(u32));
  return f->h3 && f->p3 && f->h4 && f->p4 && f->hq && f->hq3;
}
static void zfind_free(ZFind *f) { free(f->h3); free(f->p3); free(f->h4); free(f->p4); free(f->hq); free(f->hq3); }
#define ZNC 6                                /* places kept from the search; the two token-start places and the nearest one may be added to them */
#define ZSTEPS 128                           /* steps along the four-byte chain */
#define ZLOOK 32                             /* steps when only asking whether the next byte has a longer match */
/* The places for position p: up to 128 steps along the four-byte chain, keeping the ZNC longest matches (equal lengths stay
   nearest first), then the three-byte chain for matches of exactly three. *near: the nearest place of all, or 0 - 1. */
static int zfind(ZFind *f, size_t p, ZCand *out, ZCand *near)
{
  const u8 *F = f->F; const size_t n = f->n;
  near->pos = 0xFFFFFFFFu; near->len = 0;
  if (n - p < 3) return 0;
  for (; f->ins < p; f->ins++) {
    const size_t i = f->ins; const u32 a = zf_hash3(F + i);
    f->p3[i & 32767] = f->h3[a]; f->h3[a] = (u32)i + 1;
    if (n - i >= 4) { const u32 b = zf_hash4(F + i); f->p4[i & 32767] = f->h4[b]; f->h4[b] = (u32)i + 1; }
  }
  const int maxl = n - p < 258 ? (int)(n - p) : 258;
  int k = 0, steps, need = 0;                      /* need: once the list is full, a place must match beyond this many bytes to get on it */
  u32 cur;
  if (maxl >= 4) {
    const u32 v = rd_u32(F + p);
    for (cur = f->h4[zf_hash4(F + p)], steps = ZSTEPS; cur && steps; steps--) {
      const size_t c = cur - 1;
      if (p - c > 32768) break;
      if (rd_u32(F + c) == v && (!need || F[c + need] == F[p + need])) {
        const int len = 4 + zcommon(F + p + 4, F + c + 4, maxl - 4);
        if (near->pos == 0xFFFFFFFFu) { near->pos = (u32)c; near->len = (u16)len; }
        if (k < ZNC || len > out[ZNC - 1].len) {
          int i = k < ZNC ? k++ : ZNC - 1;
          while (i > 0 && out[i - 1].len < len) { out[i] = out[i - 1]; i--; }
          out[i].pos = (u32)c; out[i].len = (u16)len;
          if (len >= maxl) break;
          if (k == ZNC) need = out[ZNC - 1].len;
        }
      } else if (near->pos == 0xFFFFFFFFu && rd_u32(F + c) == v) { near->pos = (u32)c; near->len = (u16)(4 + zcommon(F + p + 4, F + c + 4, maxl - 4)); }
      const u32 nx = f->p4[c & 32767];
      if (nx >= cur) break;                        /* that slot has been reused since: the chain ends here */
      cur = nx;
    }
  }
  int three = 0;
  for (cur = f->h3[zf_hash3(F + p)], steps = 16; cur && steps && k < ZNC && three < 2; steps--) {
    const size_t c = cur - 1;
    if (p - c > 32768) break;
    if (F[c] == F[p] && F[c + 1] == F[p + 1] && F[c + 2] == F[p + 2] && (maxl < 4 || F[c + 3] != F[p + 3])) {
      out[k].pos = (u32)c; out[k].len = 3; k++; three++;
      if (near->pos == 0xFFFFFFFFu || c > near->pos) { near->pos = (u32)c; near->len = 3; }
    }
    const u32 nx = f->p3[c & 32767];
    if (nx >= cur) break;
    cur = nx;
  }
  return k;
}
/* Whether position p has a match longer than `than` bytes among the first ZLOOK places of its four-byte chain. A compressor that
   looks one byte ahead before taking a match (lazy matching) drops the match when it does. */
static int zlonger(ZFind *f, size_t p, int than)
{
  const u8 *F = f->F; const size_t n = f->n;
  if (n - p < 4 || (size_t)than >= n - p || than >= 258) return 0;
  for (; f->ins < p; f->ins++) {
    const size_t i = f->ins; const u32 a = zf_hash3(F + i);
    f->p3[i & 32767] = f->h3[a]; f->h3[a] = (u32)i + 1;
    if (n - i >= 4) { const u32 b = zf_hash4(F + i); f->p4[i & 32767] = f->h4[b]; f->h4[b] = (u32)i + 1; }
  }
  const u32 v = rd_u32(F + p); u32 cur = f->h4[zf_hash4(F + p)];
  for (int steps = ZLOOK; cur && steps; steps--) {
    const size_t c = cur - 1;
    if (p - c > 32768) break;
    if (F[c + than] == F[p + than] && rd_u32(F + c) == v && 4 + zcommon(F + p + 4, F + c + 4, than + 1 - 4) > than) return 1;
    const u32 nx = f->p4[c & 32767];
    if (nx >= cur) break;
    cur = nx;
  }
  return 0;
}
FINL int zcand_front(ZCand *l, int k, ZCand x, int at)     /* brings place x to index `at` of the list (adding it if it is not there); the longest stays first */
{
  int j = -1;
  for (int i = 0; i < k; i++) if (l[i].pos == x.pos) j = i;
  if (j < 0) { j = k++; l[j] = x; }
  if (j > at) { const ZCand t = l[j]; for (int i = j; i > at; i--) l[i] = l[i - 1]; l[at] = t; }
  return k;
}
/* At a token's start: reorder the places so that the ones a hurried compressor would take come right after the longest.
   A compressor that only remembers where its tokens began can find nothing but the last token that began with the same
   bytes: with the same four (*q4) or, for one that keys its table on three bytes, the same three (*q3). After those comes
   the nearest place of all. Also notes this token's start. *q4 and *q3: 0 if there is no such token (for *q3 also when it
   is the same place as *q4's), 1 if it is the longest match too, 2 if it now stands behind the longest.
   The list has room for ZNC + 3 places. */
static int zprefer(ZFind *f, size_t p, ZCand *l, int k, ZCand near, int *q4, int *q3)
{
  const u8 *F = f->F; const size_t n = f->n; const int maxl = n - p < 258 ? (int)(n - p) : 258;
  int slot = 1; u32 p4 = 0xFFFFFFFFu;
  *q4 = 0; *q3 = 0;
  if (n - p >= 4) {
    const u32 h = zf_hash4(F + p), q = f->hq[h];
    f->hq[h] = (u32)p + 1;
    if (q && p - (q - 1) <= 32768 && rd_u32(F + q - 1) == rd_u32(F + p)) {
      ZCand x; x.pos = q - 1; x.len = (u16)(4 + zcommon(F + p + 4, F + q - 1 + 4, maxl - 4));
      k = zcand_front(l, k, x, slot < k ? slot : k);
      *q4 = l[0].pos == x.pos ? 1 : 2; p4 = x.pos;
      if (*q4 == 2) slot++;
    }
  }
  if (n - p >= 3) {
    const u32 h = zf_hash3(F + p), q = f->hq3[h];
    f->hq3[h] = (u32)p + 1;
    if (q && q - 1 != p4 && p - (q - 1) <= 32768 && F[q - 1] == F[p] && F[q] == F[p + 1] && F[q + 1] == F[p + 2]) {
      ZCand x; x.pos = q - 1; x.len = (u16)(3 + zcommon(F + p + 3, F + q - 1 + 3, maxl - 3));
      k = zcand_front(l, k, x, slot < k ? slot : k);
      *q3 = l[0].pos == x.pos ? 1 : 2;
      if (*q3 == 2) slot++;
    }
  }
  if (near.pos != 0xFFFFFFFFu) k = zcand_front(l, k, near, slot < k ? slot : k);
  return k;
}
FINL int zlbk(int l) { return l < 3 ? 0 : (l == 3 ? 1 : (l == 4 ? 2 : (l <= 6 ? 3 : (l <= 10 ? 4 : (l <= 20 ? 5 : (l <= 64 ? 6 : 7)))))); }

typedef struct {
  int enc, state;
  const u8 *F; size_t n;
  const ZBlk *blk; size_t nblk;
  u8 *tok; size_t tlen;                           /* packing: the tokens; unpacking: where they are written */
  const u8 *in; size_t il;
  Coder z;
} PCtok;

FINL void pc_run(PCtok *b, const int enc)
{
  Coder *z = &b->z; FS f; ZFind zf; ZCand c0[ZNC + 3], n0; const u8 *F = b->F; const size_t n = b->n;
  if (!zfind_init(&zf, F, n) || !pcoder_init(z, enc, b->in, b->il, 0)) { zfind_free(&zf); pcoder_free(z); b->state = BAND_NOMEM; return; }
  pfs_open(&f, z, enc);
  size_t pos = 0; u32 cnt = 0; int prevm = 0;
  u8 *tp = b->tok;
  for (size_t bi = 0; bi < b->nblk && !z->bad; bi++) {
    const ZBlk *bk = &b->blk[bi];
    if (bk->kind == ZK_STORED) {                  /* no tokens to describe */
      if (bk->ntok > n - pos) { z->bad = 1; break; }
      if (!enc) memset(tp, 0, bk->ntok);
      tp += bk->ntok; pos += bk->ntok; prevm = 0;
      continue;
    }
    for (u32 t = 0; t < bk->ntok; t++) {
      u32 len = 0, dist = 0;
      if (!(cnt++ & 15) && !punit(z, &f, enc)) goto out;
      if (pos >= n) { z->bad = 1; break; }
      if (enc) tp += tok_get(tp, &len, &dist);
      int k = zfind(&zf, pos, c0, &n0), q4, q3;
      const int lb = k ? c0[0].len : 0, nx = lb >= 3 && pos + 1 < n ? zlonger(&zf, pos + 1, lb) : 0;
      k = zprefer(&zf, pos, c0, k, n0, &q4, &q3);
      if (!fbit(&f, enc, len != 0, z->bs + PG_CF + ((zlbk(lb) * 2 + nx) * 2 + prevm) * 4 + (q4 != 0) + 2 * (q3 != 0))) {
        if (!enc) *tp++ = 0;
        pos++; prevm = 0;
        continue;
      }
      int idx = 15, lc;
      if (enc) for (int i = 0; i < k; i++) if (c0[i].pos + dist == pos) { idx = i; break; }
      if (k) idx = fsym1(&f, enc, idx, z->cd + PG_CI + (q4 * 3 + q3) * 4 + (k < 4 ? k - 1 : 3));
      if (idx < 15) {
        if (idx >= k) { z->bad = 1; break; }
        if (!enc) dist = (u32)(pos - c0[idx].pos);
        lc = c0[idx].len;
      } else {
        const int nb = fsym1(&f, enc, enc ? bitlen(dist - 1) : 0, z->cd + PG_CD);
        u32 v = nb ? 1 : 0;
        for (int i = nb - 2; i >= 0; i--) v = v * 2 + (u32)fraw(&f, enc, enc ? (int)(((dist - 1) >> i) & 1) : 0);
        if (!enc) dist = v + 1;
        if (dist > pos) { z->bad = 1; break; }
        lc = zcommon(F + pos, F + pos - dist, n - pos < 258 ? (int)(n - pos) : 258);
      }
      if (lc < 3 || (enc && len > (u32)lc)) { z->bad = 1; break; }
      if (fbit(&f, enc, len == (u32)lc, z->bs + PG_CE + zlbk(lc))) { if (!enc) len = (u32)lc; }
      else {
        int sh = lc - (int)len, cls = enc ? (sh < 128 ? PRC[sh] : 13) : 0;
        cls = fsym1(&f, enc, cls, z->cd + PG_CS);
        if (cls > 13) { z->bad = 1; break; }
        if (PLN[cls]) sh = fextra(&f, enc, sh - PCB[cls], z->bs + PG_CX + cls * 40, PLN[cls], PCB[cls]);
        else if (!enc) sh = PCB[cls];
        if (!enc) { if (sh < 1 || sh > lc - 3) { z->bad = 1; break; } len = (u32)(lc - sh); }
      }
      if (!enc) tp += tok_put(tp, len, dist);
      pos += len; prevm = 1;
    }
  }
  if (!z->bad && pos != n) z->bad = 1;
  if (!z->bad && !z->out.fail) pfs_close(&f, z, enc);
out:
  if (!enc) b->tlen = (size_t)(tp - b->tok);
  b->state = z->out.fail ? BAND_NOMEM : (z->bad ? BAND_BAD : BAND_OK);
  pcoder_free(z); zfind_free(&zf);
}
static NOINL void pc_enc(PCtok *b) { pc_run(b, 1); }
static NOINL void pc_dec(PCtok *b) { pc_run(b, 0); }

/* ---------- running tasks on several threads ---------- */
#ifndef IMGPACK_NO_THREADS
typedef struct { char *items; size_t isz; int n, next; void (*fn)(void *); pthread_mutex_t mu; } TPool;
static void *tpool_worker(void *arg)
{
  TPool *p = (TPool *)arg;
  for (;;) {
    pthread_mutex_lock(&p->mu);
    const int i = p->next < p->n ? p->next++ : -1;
    pthread_mutex_unlock(&p->mu);
    if (i < 0) return NULL;
    p->fn(p->items + (size_t)i * p->isz);
  }
}
#endif
static void run_tasks(void *items, size_t isz, int n, int threads, void (*fn)(void *))
{
#ifndef IMGPACK_NO_THREADS
  const int want = threads < n ? threads : n;
  TPool p; p.items = (char *)items; p.isz = isz; p.n = n; p.next = 0; p.fn = fn;
  if (want > 1 && pthread_mutex_init(&p.mu, NULL) == 0) {
    pthread_t th[64]; int started = 0;
    for (int i = 1; i < want && started < 64; i++) if (pthread_create(&th[started], NULL, tpool_worker, &p) == 0) started++;
    tpool_worker(&p);
    for (int i = 0; i < started; i++) pthread_join(th[i], NULL);
    pthread_mutex_destroy(&p.mu);
    return;
  }
#else
  (void)threads;
#endif
  for (int i = 0; i < n; i++) fn((char *)items + (size_t)i * isz);
}

/* ---------- PNG: the chunk ----------
   u32 length, bytes     everything before the first IDAT chunk (signature, IHDR, any other chunks)
   u32 length, bytes     everything after the last IDAT chunk, up to the end of IEND
   u32 IDAT chunks, u32 their size (all but the last), or 0xFFFFFFFF followed by every size
   2 bytes zlib header, u8 the padding bits after the last block, u8 mode
   mode 0 (A): u8 strategy, level, filtered, memory level, window bits | u32 length, corrections | u32 length, block table | pixels
   mode 1 (B): u32 length, block table | u32 length, coded tokens and literals
   mode 2 (C): u32 length, block table | u32 length, coded tokens | pixels
   pixels:     [an interlaced image of 8 bits a sample or more: u32 length, the coded filter bytes of its rows] |
               u8 bands | per band u32 coded length | the bands
               (such an image is coded as plain rows, each behind a zero byte in place of a filter byte: see png_weave)
   a band:     u8 how its rows are coded: 0 plain (the pixel model and the fast coder), 1 a drawing (tokens, see
               "PNG: drawings"), 2 or 3 bit by bit (the max level's mixing coder, with the first or the second
               pixel model); 16 more if the pixels are coded as the (Y, Cb, Cr) of a JPEG, and then the lists
               described at "PNG: pictures that were JPEGs" come next; then the rows
   Block table: u8 1, count (the blocks are zlib's own: full symbol buffers, fixed or dynamic as zlib would choose)
             or u8 0, count, then per block: tokens, u8 kind (+128: a byte of padding bits follows; +64: miniz began a new
                piece of input here), and for kept headers their bit count and bits. Counts are 7 bits per byte, lowest
                first, the top bit meaning more follow.
   A chunk of type 2, written by the first release with PNG support, has the same layout, but its bands have no kind
   byte and are always plain, and its pixel model lacks the linear prediction (see px_byte). */
static void png_put_table(Buf *bt, const ZBlk *b, size_t nb, int regular, int pieces)
{
  buf_put(bt, (u8)regular); buf_var(bt, (u32)nb);
  if (regular) return;
  for (size_t i = 0; i < nb; i++) {
    buf_var(bt, b[i].ntok); buf_put(bt, (u8)(b[i].kind | (b[i].padv ? 128 : 0) | (pieces && b[i].piece ? 64 : 0)));
    if (b[i].padv) buf_put(bt, b[i].padv);
    if (b[i].kind == ZK_RAW) { buf_var(bt, b[i].hlen); buf_write(bt, b[i].hraw, ((size_t)b[i].hlen + 7) / 8); }
  }
}
/* Unpacking: the block table. ntot and bn are for a regular table: all the tokens, and how many fill a block.
   NULL with *err 1 if it is not valid, NULL with *err 0 if memory ran out. */
static ZBlk *png_get_table(const u8 *t, size_t tl, size_t *nbp, int allow_regular, u32 ntot, u32 bn, int *err)
{
  const u8 *q = t, *end = t + tl; u32 nb, v;
  *err = 1;
  if (tl < 2) return NULL;
  const int regular = *q++;
  if (regular > 1 || (regular && !allow_regular) || !rd_var(&q, end, &nb) || !nb) return NULL;
  if (regular ? (q != end || (u64)(nb - 1) * bn > ntot) : nb > tl) return NULL;
  ZBlk *b = (ZBlk *)calloc(nb, sizeof(ZBlk));
  if (!b) { *err = 0; return NULL; }
  for (u32 i = 0; i < nb; i++) {
    if (regular) { b[i].kind = ZK_AUTO; b[i].ntok = i + 1 < nb ? bn : ntot - (nb - 1) * bn; continue; }
    if (!rd_var(&q, end, &v) || q >= end) { free(b); return NULL; }
    const int kb = *q++;
    b[i].ntok = v; b[i].kind = (u8)(kb & 63); b[i].piece = (u8)((kb >> 6) & 1);
    if (b[i].kind > ZK_RAW) { free(b); return NULL; }
    if (kb & 128) { if (q >= end) { free(b); return NULL; } b[i].padv = *q++; }
    if (b[i].kind == ZK_RAW) {
      if (!rd_var(&q, end, &v) || v > 8192 || ((size_t)v + 7) / 8 > (size_t)(end - q)) { free(b); return NULL; }
      b[i].hlen = v; b[i].hraw = q; q += ((size_t)v + 7) / 8;
    }
  }
  if (q != end) { free(b); return NULL; }
  *nbp = nb; *err = 0;
  return b;
}

/* An interlaced image between the file's layout (seven passes, each row behind its filter byte) and plain rows R, each
   behind a zero byte, so that R can be coded like an image that is not interlaced: a pass is a coarse picture of its own
   and predicts far worse. back 0: U -> R. back 1: R -> the pixel bytes of U, whose filter bytes are left alone.
   Only for 8 bits a sample or more. R is never longer than U, because every row of the image is a row of some pass. */
static void png_weave(const Png *g, u8 *U, u8 *R, int back)
{
  const size_t bpp = (size_t)g->bpp, sw = (size_t)g->w * bpp + 1;
  PRow r;
  if (!back) for (u32 y = 0; y < g->h; y++) R[(size_t)y * sw] = 0;
  for (int more = prow_first(g, &r); more; more = prow_next(g, &r)) {
    u8 *row = R + ((size_t)A7Y0[r.pass] + (size_t)r.y * A7DY[r.pass]) * sw + 1 + (size_t)A7X0[r.pass] * bpp, *p = U + r.pos + 1;
    const size_t step = (size_t)A7DX[r.pass] * bpp, n = r.rb / bpp;
    for (size_t k = 0; k < n; k++, row += step, p += bpp) { if (back) memcpy(p, row, bpp); else memcpy(row, p, bpp); }
  }
}
static int png_woven(const Png *g, int old) { return !old && g->interlace && g->depth >= 8; }
/* The filter bytes of such an image's rows, pass after pass: each in the context of the one before it in its pass. */
static int pfilt_run(const Png *g, u8 *U, Coder *z, int enc, const u8 *in, size_t il)
{
  FS f; PRow r; u32 cnt = 0; int prev = 6;
  if (!pcoder_init(z, enc, in, il, 0)) { pcoder_free(z); return BAND_NOMEM; }
  pfs_open(&f, z, enc);
  for (int more = prow_first(g, &r); more; more = prow_next(g, &r)) {
    if (!(cnt++ & 63) && !punit(z, &f, enc)) break;
    if (r.y == 0) prev = 6;
    const int ft = fsym1(&f, enc, enc ? U[r.pos] : 0, z->cd + PG_TF + prev);
    if (ft > 4) { z->bad = 1; break; }
    if (!enc) U[r.pos] = (u8)ft;
    prev = ft;
  }
  if (!z->bad && !z->out.fail) pfs_close(&f, z, enc);
  const int st = z->out.fail ? BAND_NOMEM : (z->bad ? BAND_BAD : BAND_OK);
  pcoder_free(z);
  return st;
}

static int png_pick_bands(const Png *g)
{
  int nb = g->interlace ? 1 : (int)(g->nfilt / PNG_BAND_BYTES);
  if (nb > MAX_BANDS) nb = MAX_BANDS;
  if (imgpack_debug_bands > 0 && !g->interlace) nb = imgpack_debug_bands;
  if ((u32)nb > g->h) nb = (int)g->h;
  if (nb > 255) nb = 255;
  return nb < 1 ? 1 : nb;
}
static void png_set_bands(PBand *bands, int nb, const PJob *job, int enc)
{
  for (int i = 0; i < nb; i++) {
    bands[i].job = job; bands[i].enc = enc;
    bands[i].y0 = (u32)((u64)i * job->g->h / (u32)nb); bands[i].y1 = (u32)((u64)(i + 1) * job->g->h / (u32)nb);
  }
}

int imgpack_debug_png_mode = -1;           /* test hook: 0, 1 or 2 makes the packer use that mode whenever it can */
#ifdef IMGPACK_STATS
int imgpack_stat_png[8];                  /* how the last PNG was packed: mode (-1: stored), strategy, level, filtered, memory level, window bits, bytes of corrections (-1: zlib's choices do not fit), regular block table */
int imgpack_stat_pngb[5];                 /* and how many of its bands were coded plainly, as drawings, bit by bit; how many of the last with the second model; how many of all as (Y, Cb, Cr) */
double imgpack_stat_px[8]; unsigned imgpack_stat_pxn[8];      /* and, for the bands coded bit by bit, the bits and decisions by kind: zero or not, sign, bit length, low bits, palette bits, filter bytes */
#endif

/* Try to repack the PNG at d. Returns 1 and appends a chunk to out, or 0 if it must be stored as it is. */
static int png_encode_chunk(const u8 *d, size_t n, Buf *out, size_t *used, int level, int threads)
{
  Png g; ZParse ps; int ok = 0, regular = 0;
#ifdef IMGPACK_STATS
  imgpack_stat_png[0] = -1;
#endif
  if (!png_parse(d, n, &g) || g.nfilt > PNG_MAX_FILT) return 0;
  u8 *zcopy = NULL; const u8 *zs = d + g.idat_first + 8;      /* the compressed stream in one piece */
  if (g.nidat > 1) {
    zcopy = (u8 *)malloc(g.zlen);
    if (!zcopy) return 0;
    size_t p = g.idat_first, o = 0;
    while (p < g.idat_end) { const u32 len = be32(d + p); memcpy(zcopy + o, d + p + 8, len); o += len; p += 12 + (size_t)len; }
    zs = zcopy;
  }
  if (!inflate_parse(zs, g.zlen, g.nfilt, &ps)) { free(zcopy); return 0; }
  const size_t nf = g.nfilt;
  Buf hb = { 0, 0, 0, 0 }, cor = { 0, 0, 0, 0 }, zt = { 0, 0, 0, 0 }, bta = { 0, 0, 0, 0 }, btx = { 0, 0, 0, 0 };
  u8 *U = (u8 *)malloc(nf + 8), *etok = NULL; u32 *bcount = NULL; ZBlk *blka = NULL; PBand *bands = NULL;
  PTok pb; PCtok pc; memset(&pb, 0, sizeof pb); memset(&pc, 0, sizeof pc);
  int nbands = 0, oka = 0, okb = 0, okc = 0, okp = 0;
  ZCfg cfg; PJob job; Png gw = g; u8 *R = NULL; Coder zf; int okf = 0;
  memset(&cfg, 0, sizeof cfg); memset(&zf, 0, sizeof zf);
  if (!U) goto done;
  {                                               /* the pixel bytes; a filter type that does not exist ends it here */
    PRow r;
    for (int more = prow_first(&g, &r); more; more = prow_next(&g, &r)) {
      if (ps.F[r.pos] > 4) goto done;
      png_row_filter(U + r.pos, ps.F + r.pos, U + r.pos, r.y ? U + r.pos - (r.rb + 1) : NULL, r.rb, g.bpp, 0);
    }
  }
  /* can the stream be written again from its tokens at all? */
  if (!zblocks_classify(&ps, zs, &hb) || !zstream_build(&zt, ps.F, nf, ps.tok, ps.tlen, ps.b, ps.nb, ps.zhdr, ps.endpad)
      || zt.n != g.zlen || memcmp(zt.d, zs, g.zlen)) goto done;
  png_put_table(&btx, ps.b, ps.nb, 0, 0);
  if (btx.fail) goto done;
  /* mode A: zlib's choices */
  if (zcfg_find(&ps, &cfg) != (size_t)-1) {
    ZRun r; memset(&r, 0, sizeof r);
    r.c = &cfg; r.F = ps.F; r.n = nf; r.stop = (size_t)-1; r.atok = ps.tok; r.blk = ps.b; r.nblk = ps.nb; r.cor = &cor; r.maxcor = (size_t)-1;
    if (ps.nstored) {
      etok = (u8 *)malloc(nf + 8); bcount = (u32 *)malloc(ps.nb * sizeof(u32)); blka = (ZBlk *)malloc(ps.nb * sizeof(ZBlk));
      r.etok = etok; r.bcount = bcount;
    }
    if ((!ps.nstored || (etok && bcount && blka)) && zemu(&r) && !r.over && !r.bad && !cor.fail) {
      if (ps.nstored) {                           /* the stored blocks took zlib's tokens: check that the stream still comes out */
        for (size_t i = 0; i < ps.nb; i++) { blka[i] = ps.b[i]; blka[i].ntok = bcount[i]; }
        zt.n = 0;
        oka = zstream_build(&zt, ps.F, nf, etok, r.etlen, blka, ps.nb, ps.zhdr, ps.endpad) && zt.n == g.zlen && !memcmp(zt.d, zs, g.zlen);
        if (oka) png_put_table(&bta, blka, ps.nb, 0, cfg.func == ZF_MINIZ);
      } else {
        const u32 bn = (1u << (cfg.mem + 6)) - 1;
        regular = cfg.func != ZF_MINIZ;
        for (size_t i = 0; i < ps.nb && regular; i++)
          regular = ps.b[i].autok == ps.b[i].type && ps.b[i].kind != ZK_RAW && (i + 1 < ps.nb ? ps.b[i].ntok == bn : ps.b[i].ntok <= bn);
        png_put_table(&bta, ps.b, ps.nb, regular, cfg.func == ZF_MINIZ);
        oka = 1;
      }
      if (bta.fail) oka = 0;
    }
  }
  /* the pixels, for modes A and C */
  const int woven = png_woven(&g, 0);
  if (woven) {
    gw.interlace = 0; gw.nfilt = (size_t)g.h * ((size_t)g.w * (size_t)g.bpp + 1);
    R = (u8 *)malloc(gw.nfilt + 8);
    if (R) { png_weave(&g, U, R, 0); okf = pfilt_run(&g, U, &zf, 1, NULL, 0) == BAND_OK; }
  }
  nbands = png_pick_bands(woven ? &gw : &g);
  bands = (PBand *)calloc((size_t)nbands, sizeof(PBand));
  job.g = woven ? &gw : &g; job.U = woven ? R : U; job.level = level; job.old = 0;
  if (bands && (!woven || okf)) {
    png_set_bands(bands, nbands, &job, 1);
    run_tasks(bands, sizeof(PBand), nbands, threads, pband_task);
    okp = 1;
    for (int i = 0; i < nbands; i++) if (bands[i].state != BAND_OK) okp = 0;
  }
  /* mode C: when zlib's choices do not fit, or fit only with many corrections */
  if (okp && (!oka || cor.n * 100 > g.zlen || level == IMGPACK_MAX || imgpack_debug_png_mode == 2)) {
    pc.enc = 1; pc.F = ps.F; pc.n = nf; pc.blk = ps.b; pc.nblk = ps.nb; pc.tok = ps.tok;
    pc_enc(&pc);
    okc = pc.state == BAND_OK;
  }
  /* mode B: for images that deflate squeezed hard, where its matches may be worth more than the pixel model */
  if (!okp || level == IMGPACK_MAX || g.zlen * 3 <= nf || g.ctype == 3 || g.depth < 8 || imgpack_debug_png_mode == 1) {
    pb.g = &g; pb.enc = 1; pb.F = ps.F; pb.U = U; pb.n = nf; pb.blk = ps.b; pb.nblk = ps.nb; pb.tok = ps.tok;
    pb_enc(&pb);
    okb = pb.state == BAND_OK;
  }
  {
    size_t px = 1 + (woven ? 4 + zf.out.n : 0), sa, sb = 4 + btx.n + 4 + pb.z.out.n, sc;
    for (int i = 0; i < nbands && okp; i++) px += 4 + bands[i].z.out.n;
    sa = 5 + 4 + cor.n + 4 + bta.n + px; sc = 4 + btx.n + 4 + pc.z.out.n + px;
    oka = oka && okp;
    int mode = -1; size_t best = (size_t)-1;
    if (oka) { mode = 0; best = sa; }
    if (okc && sc < best) { mode = 2; best = sc; }
    if (okb && sb < best) { mode = 1; best = sb; }
    if (imgpack_debug_png_mode == 0 && oka) mode = 0; else if (imgpack_debug_png_mode == 1 && okb) mode = 1; else if (imgpack_debug_png_mode == 2 && okc) mode = 2;
    const size_t before = out->n, hl = g.idat_first, tl = g.used - g.idat_end;
    if (mode < 0) goto done;
    buf_put(out, 3);
    buf_u32(out, (u32)hl); buf_write(out, d, hl);
    buf_u32(out, (u32)tl); buf_write(out, d + g.idat_end, tl);
    buf_u32(out, g.nidat); buf_u32(out, g.idat_even ? g.idat_size : 0xFFFFFFFFu);
    if (!g.idat_even) for (size_t p = g.idat_first; p < g.idat_end; p += 12 + (size_t)be32(d + p)) buf_u32(out, be32(d + p));
    buf_put(out, ps.zhdr[0]); buf_put(out, ps.zhdr[1]); buf_put(out, (u8)ps.endpad); buf_put(out, (u8)mode);
    if (mode == 0) {
      buf_put(out, cfg.func); buf_put(out, cfg.level); buf_put(out, cfg.filtered); buf_put(out, cfg.mem); buf_put(out, cfg.wbits);
      buf_u32(out, (u32)cor.n); buf_write(out, cor.d, cor.n);
      buf_u32(out, (u32)bta.n); buf_write(out, bta.d, bta.n);
    } else {
      const Buf *td = mode == 1 ? &pb.z.out : &pc.z.out;
      buf_u32(out, (u32)btx.n); buf_write(out, btx.d, btx.n);
      buf_u32(out, (u32)td->n); buf_write(out, td->d, td->n);
    }
    if (mode != 1) {
      if (woven) { buf_u32(out, (u32)zf.out.n); buf_write(out, zf.out.d, zf.out.n); }
      buf_put(out, (u8)nbands);
      for (int i = 0; i < nbands; i++) buf_u32(out, (u32)bands[i].z.out.n);
      for (int i = 0; i < nbands; i++) buf_write(out, bands[i].z.out.d, bands[i].z.out.n);
    }
    ok = !out->fail && out->n - before < g.used;  /* no gain: store the PNG as it is */
    if (!ok) out->n = before;
#ifdef IMGPACK_STATS
    { const int di[8] = { ok ? mode : -1, cfg.func, cfg.level, cfg.filtered, cfg.mem, cfg.wbits, oka ? (int)cor.n : -1, regular }; memcpy(imgpack_stat_png, di, sizeof di); }
    memset(imgpack_stat_pngb, 0, sizeof imgpack_stat_pngb);
    for (int k = 0; k < 8; k++) { imgpack_stat_px[k] = 0; imgpack_stat_pxn[k] = 0; }
    if (ok && mode != 1) for (int i = 0; i < nbands; i++) if (bands[i].z.out.n) {
      const int how = bands[i].z.out.d[0] & 15;
      imgpack_stat_pngb[how > 2 ? 2 : how]++; imgpack_stat_pngb[3] += how == 3; imgpack_stat_pngb[4] += bands[i].z.out.d[0] >> 4;
      if (how >= 2) for (int k = 0; k < 8; k++) { imgpack_stat_px[k] += bands[i].z.cost[k]; imgpack_stat_pxn[k] += bands[i].z.cnt[k]; }      /* the band's last coder was the one that was kept */
    }
#else
    (void)regular;
#endif
  }
done:
  if (bands) for (int i = 0; i < nbands; i++) free(bands[i].z.out.d);
  free(bands); free(pb.z.out.d); free(pc.z.out.d); free(U); free(etok); free(bcount); free(blka); free(zcopy); free(R); free(zf.out.d);
  free(hb.d); free(cor.d); free(zt.d); free(bta.d); free(btx.d);
  zparse_free(&ps);
  if (ok) *used = g.used;
  return ok;
}

/* Unpacking: the pixel bands at *qp, decoded into U and filtered into F. */
static int png_decode_pixels(const u8 **qp, const u8 *end, const Png *g, u8 *U, u8 *F, int threads, int old)
{
  const u8 *q = *qp;
  const int woven = png_woven(g, old);
  Png gw = *g; u8 *R = NULL;
  if (woven) {                                    /* the filter bytes first; the pixels arrive as plain rows */
    if ((size_t)(end - q) < 4) return IMGPACK_ERR_DAMAGED;
    const size_t fl = rd_u32(q); q += 4;
    if (fl > (size_t)(end - q)) return IMGPACK_ERR_DAMAGED;
    Coder zf;
    const int st = pfilt_run(g, U, &zf, 0, q, fl);
    if (st != BAND_OK) return st == BAND_NOMEM ? IMGPACK_ERR_MEMORY : IMGPACK_ERR_DAMAGED;
    q += fl;
    gw.interlace = 0; gw.nfilt = (size_t)g->h * ((size_t)g->w * (size_t)g->bpp + 1);
  }
  if (q >= end) return IMGPACK_ERR_DAMAGED;
  const int nbands = *q++;
  if (nbands < 1 || (u32)nbands > g->h || (g->interlace && !woven && nbands != 1) || (size_t)nbands * 4 > (size_t)(end - q)) return IMGPACK_ERR_DAMAGED;
  const u8 *lens = q; q += (size_t)nbands * 4;
  size_t tot = 0;
  for (int i = 0; i < nbands; i++) { const size_t l = rd_u32(lens + 4 * i); if (l > (size_t)(end - q) - tot) return IMGPACK_ERR_DAMAGED; tot += l; }
  PBand *bands = (PBand *)calloc((size_t)nbands, sizeof(PBand));
  if (woven) R = (u8 *)malloc(gw.nfilt + 8);
  if (!bands || (woven && !R)) { free(bands); free(R); return IMGPACK_ERR_MEMORY; }
  PJob job; job.g = woven ? &gw : g; job.U = woven ? R : U; job.level = 0; job.old = old;
  int rc = IMGPACK_OK;
  png_set_bands(bands, nbands, &job, 0);
  for (int i = 0; i < nbands; i++) { bands[i].in = q; bands[i].il = rd_u32(lens + 4 * i); q += bands[i].il; }
  run_tasks(bands, sizeof(PBand), nbands, threads, pband_task);
  for (int i = 0; i < nbands; i++) {
    if (bands[i].state == BAND_NOMEM) rc = IMGPACK_ERR_MEMORY;
    else if (bands[i].state != BAND_OK && rc == IMGPACK_OK) rc = IMGPACK_ERR_DAMAGED;
  }
  free(bands);
  if (woven && rc == IMGPACK_OK) png_weave(g, U, R, 1);
  free(R);
  if (rc == IMGPACK_OK) {                         /* pixel bytes back to filtered bytes */
    PRow r;
    for (int more = prow_first(g, &r); more; more = prow_next(g, &r))
      png_row_filter(F + r.pos, U + r.pos, U + r.pos, r.y ? U + r.pos - (r.rb + 1) : NULL, r.rb, g->bpp, 1);
    memset(F + g->nfilt, 0, ZPAD);
  }
  *qp = q;
  return rc;
}

/* Unpacking a PNG chunk. room: how many bytes the file may still grow by. */
static int png_decode_chunk(const u8 *p, size_t n, size_t *used, Buf *out, int threads, size_t room, int old)
{
  static const u8 sig[8] = { 0x89, 'P', 'N', 'G', 13, 10, 26, 10 };
  const u8 *q = p, *end = p + n;
  Png g; memset(&g, 0, sizeof g);
  *used = n;
  if (n < 8) return IMGPACK_ERR_DAMAGED;
  const size_t hl = rd_u32(q); q += 4;
  if (hl < 33 || hl > (size_t)(end - q)) return IMGPACK_ERR_DAMAGED;
  const u8 *head = q; q += hl;
  if (memcmp(head, sig, 8) || be32(head + 8) != 13 || memcmp(head + 12, "IHDR", 4) || !png_ihdr(head + 16, &g)) return IMGPACK_ERR_DAMAGED;
  if ((size_t)(end - q) < 4) return IMGPACK_ERR_DAMAGED;
  const size_t tl = rd_u32(q); q += 4;
  if (tl > (size_t)(end - q)) return IMGPACK_ERR_DAMAGED;
  const u8 *tail = q; q += tl;
  if ((size_t)(end - q) < 12) return IMGPACK_ERR_DAMAGED;
  const u32 nidat = rd_u32(q), isz = rd_u32(q + 4); q += 8;
  const u8 *sizes = NULL;
  if (!nidat) return IMGPACK_ERR_DAMAGED;
  if (isz == 0xFFFFFFFFu) { if (nidat > (size_t)(end - q) / 4) return IMGPACK_ERR_DAMAGED; sizes = q; q += (size_t)nidat * 4; }
  if ((size_t)(end - q) < 4) return IMGPACK_ERR_DAMAGED;
  const u8 zhdr[2] = { q[0], q[1] }; const int endpad = q[2], mode = q[3]; q += 4;
  const size_t nf = g.nfilt;
  if (mode > 2 || nf > PNG_MAX_FILT || hl > room || tl > room - hl || (u64)nidat * 12 > room - hl - tl) return IMGPACK_ERR_DAMAGED;       /* the packer never makes a larger one */
  const size_t zmax = room - hl - tl - (size_t)nidat * 12;    /* the most the compressed stream can be */
  if (zmax < 6 || (u64)nf > (u64)zmax * 1032 + 1024) return IMGPACK_ERR_DAMAGED;       /* deflate cannot expand further than that */
  int rc = IMGPACK_OK, err = 1;
  u8 *F = (u8 *)malloc(nf + ZPAD), *U = (u8 *)malloc(nf + 8), *tok = (u8 *)malloc(nf + 8);
  ZBlk *blk = NULL; size_t nblk = 0, tlen = 0;
  Buf zt = { 0, 0, 0, 0 };
  if (!F || !U || !tok) { rc = IMGPACK_ERR_MEMORY; goto done; }
  if (mode == 0) {
    ZCfg cfg;
    if ((size_t)(end - q) < 9) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    cfg.func = q[0]; cfg.level = q[1]; cfg.filtered = q[2]; cfg.mem = q[3]; cfg.wbits = q[4]; q += 5;
    if (!zcfg_valid(&cfg)) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const size_t cl = rd_u32(q); q += 4;
    if (cl > (size_t)(end - q)) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const u8 *cor = q; q += cl;
    if ((size_t)(end - q) < 4) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const size_t bl = rd_u32(q); q += 4;
    if (bl > (size_t)(end - q)) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const u8 *bt = q; q += bl;
    rc = png_decode_pixels(&q, end, &g, U, F, threads, old);
    if (rc != IMGPACK_OK) goto done;
    ZRun r; memset(&r, 0, sizeof r);
    r.c = &cfg; r.F = F; r.n = nf; r.stop = (size_t)-1; r.cin = cor; r.cend = cor + cl; r.etok = tok;
    if (bl && bt[0] == 0) {                       /* the blocks are listed: the emulation may need to know where they end */
      blk = png_get_table(bt, bl, &nblk, 0, 0, 0, &err);
      if (!blk) { rc = err ? IMGPACK_ERR_DAMAGED : IMGPACK_ERR_MEMORY; goto done; }
      r.blk = blk; r.nblk = nblk;
    }
    if (!zemu(&r)) { rc = IMGPACK_ERR_MEMORY; goto done; }
    if (r.bad) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    tlen = r.etlen;
    if (!blk) blk = png_get_table(bt, bl, &nblk, 1, r.ntok, (1u << (cfg.mem + 6)) - 1, &err);
  } else {
    if ((size_t)(end - q) < 4) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const size_t bl = rd_u32(q); q += 4;
    if (bl > (size_t)(end - q)) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const u8 *bt = q; q += bl;
    if ((size_t)(end - q) < 4) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const size_t dl = rd_u32(q); q += 4;
    if (dl > (size_t)(end - q)) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    const u8 *td = q; q += dl;
    blk = png_get_table(bt, bl, &nblk, 0, 0, 0, &err);
    if (!blk) { rc = err ? IMGPACK_ERR_DAMAGED : IMGPACK_ERR_MEMORY; goto done; }
    if (mode == 1) {
      PTok pb; memset(&pb, 0, sizeof pb); pb.old = old;
      pb.g = &g; pb.enc = 0; pb.F = F; pb.U = U; pb.n = nf; pb.blk = blk; pb.nblk = nblk; pb.tok = tok; pb.in = td; pb.il = dl;
      pb_dec(&pb);
      if (pb.state != BAND_OK) { rc = pb.state == BAND_NOMEM ? IMGPACK_ERR_MEMORY : IMGPACK_ERR_DAMAGED; goto done; }
      tlen = pb.tlen;
    } else {
      rc = png_decode_pixels(&q, end, &g, U, F, threads, old);
      if (rc != IMGPACK_OK) goto done;
      PCtok pc; memset(&pc, 0, sizeof pc);
      pc.enc = 0; pc.F = F; pc.n = nf; pc.blk = blk; pc.nblk = nblk; pc.tok = tok; pc.in = td; pc.il = dl;
      pc_dec(&pc);
      if (pc.state != BAND_OK) { rc = pc.state == BAND_NOMEM ? IMGPACK_ERR_MEMORY : IMGPACK_ERR_DAMAGED; goto done; }
      tlen = pc.tlen;
    }
  }
  if (!blk) { rc = err ? IMGPACK_ERR_DAMAGED : IMGPACK_ERR_MEMORY; goto done; }
  if (!zstream_build(&zt, F, nf, tok, tlen, blk, nblk, zhdr, endpad)) { rc = zt.fail ? IMGPACK_ERR_MEMORY : IMGPACK_ERR_DAMAGED; goto done; }
  if (zt.n > zmax) { rc = IMGPACK_ERR_DAMAGED; goto done; }
  {                                               /* the file: head, the IDAT chunks, tail */
    size_t left = zt.n, at = 0;
    if (sizes) { u64 s = 0; for (u32 i = 0; i < nidat; i++) s += rd_u32(sizes + 4 * (size_t)i); if (s != zt.n) { rc = IMGPACK_ERR_DAMAGED; goto done; } }
    else if ((u64)isz * (nidat - 1) > zt.n) { rc = IMGPACK_ERR_DAMAGED; goto done; }
    buf_write(out, head, hl);
    for (u32 i = 0; i < nidat; i++) {
      const size_t len = sizes ? rd_u32(sizes + 4 * (size_t)i) : (i + 1 < nidat ? isz : left);
      buf_be32(out, (u32)len);
      const size_t ct = out->n;
      buf_write(out, (const u8 *)"IDAT", 4); buf_write(out, zt.d + at, len);
      if (out->fail) break;
      buf_be32(out, crc32(out->d + ct, 4 + len));
      at += len; left -= len;
    }
    buf_write(out, tail, tl);
  }
done:
  free(F); free(U); free(tok); free(blk); free(zt.d);
  *used = (size_t)(q - p);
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
  static const u8 pngsig[8] = { 0x89, 'P', 'N', 'G', 13, 10, 26, 10 };
  size_t pos = 0, raw = 0, jp = (size_t)-1, pg = (size_t)-1;      /* jp, pg: the next byte that could start a JPEG or a PNG */
  for (;;) {
    if (jp == (size_t)-1 || jp < pos) { const u8 *x = pos < n ? (const u8 *)memchr(d + pos, 0xFF, n - pos) : NULL; jp = x ? (size_t)(x - d) : n; }
    if (pg == (size_t)-1 || pg < pos) { const u8 *x = pos < n ? (const u8 *)memchr(d + pos, 0x89, n - pos) : NULL; pg = x ? (size_t)(x - d) : n; }
    pos = jp < pg ? jp : pg;
    if (pos + 3 >= n) break;
    Buf c = { 0, 0, 0, 0 }; size_t used = 0; int got = 0;
    if (pos == jp) { if (d[pos + 1] == 0xD8 && d[pos + 2] == 0xFF) got = jpeg_encode_chunk(d + pos, n - pos, &c, &used, level, threads); }
    else if (n - pos >= 8 && !memcmp(d + pos, pngsig, 8)) got = png_encode_chunk(d + pos, n - pos, &c, &used, level, threads);
    if (got) {
      if (pos > raw) put_raw(&out, d + raw, pos - raw);
      buf_write(&out, c.d, c.n);
      pos += used; raw = pos;
    } else pos++;
    free(c.d);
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
    } else if (type == 2 || type == 3) {       /* 2: the earlier PNG coding */
      size_t used = 0;
      rc = png_decode_chunk(d + p, n - p, &used, &out, threads, total - out.n, type == 2);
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
