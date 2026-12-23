/* imgpack_cli.c -- command-line front end for the imgpack library
 * build: cc -O2 -o imgpack imgpack.c imgpack_cli.c -lpthread
 * use:   imgpack c in.jpg out.imp [-l 1|2] [-t threads] [-n]      (-l 2 = smallest files; -n skips the built-in self-check)
 *        imgpack d in.imp out.jpg [-t threads]           (exit code 1 if the file is damaged)
 */
#include "imgpack.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

extern int imgpack_debug_bands;
#ifdef IMGPACK_TEST_ALLOC
extern long imgpack_test_fail_at;
#endif
#ifdef IMGPACK_STATS
extern const char *imgpack_stat_name[]; extern double imgpack_stat_cost[]; extern unsigned imgpack_stat_cnt[];
#endif

static uint8_t *read_file(const char *path, size_t *n)
{
  FILE *f = fopen(path, "rb");
  if (!f) return NULL;
  fseek(f, 0, SEEK_END); const long sz = ftell(f); fseek(f, 0, SEEK_SET);
  if (sz < 0) { fclose(f); return NULL; }
  uint8_t *d = (uint8_t *)malloc(sz ? (size_t)sz : 1);
  if (d && fread(d, 1, (size_t)sz, f) != (size_t)sz) { free(d); d = NULL; }
  fclose(f); *n = (size_t)sz;
  return d;
}
static int write_file(const char *path, const uint8_t *d, size_t n)
{
  FILE *f = fopen(path, "wb");
  if (!f) return 0;
  const int ok = fwrite(d, 1, n, f) == n;
  return fclose(f) == 0 && ok;
}

int main(int argc, char **argv)
{
  if (argc < 4 || (strcmp(argv[1], "c") && strcmp(argv[1], "d"))) {
    fprintf(stderr, "usage: imgpack c in.jpg out.imp [-l 1|2] [-t threads] [-n]\n       imgpack d in.imp out.jpg [-t threads]\n");
    return 2;
  }
  int threads = 0, verify = 1, stats = 0, level = IMGPACK_FAST;
  if (getenv("IMGPACK_LEVEL")) level = atoi(getenv("IMGPACK_LEVEL"));      /* lets test scripts pick the level */
  for (int i = 4; i < argc; i++) {
    if (!strcmp(argv[i], "-n")) verify = 0;
    else if (!strcmp(argv[i], "-s")) stats = 1;
    else if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-l") && i + 1 < argc) level = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-b") && i + 1 < argc) imgpack_debug_bands = atoi(argv[++i]);
  }
  size_t n = 0, on = 0; uint8_t *out = NULL;
#ifdef IMGPACK_TEST_ALLOC
  if (getenv("IMGPACK_FAIL_AT")) imgpack_test_fail_at = atol(getenv("IMGPACK_FAIL_AT"));
#endif
  uint8_t *d = read_file(argv[2], &n);
  if (!d) { fprintf(stderr, "imgpack: cannot read %s\n", argv[2]); return 2; }
  const int rc = argv[1][0] == 'c' ? imgpack_compress(d, n, &out, &on, level, threads, verify) : imgpack_decompress(d, n, &out, &on, threads);
  if (rc != IMGPACK_OK) {
    fprintf(stderr, "imgpack: %s\n", rc == IMGPACK_ERR_DAMAGED ? "damaged or not an imgpack file" : rc == IMGPACK_ERR_MEMORY ? "out of memory" : "input too large");
    free(d);
    return rc == IMGPACK_ERR_DAMAGED ? 1 : 2;
  }
  if (!write_file(argv[3], out, on)) { fprintf(stderr, "imgpack: cannot write %s\n", argv[3]); return 2; }
#ifdef IMGPACK_STATS
  if (stats && argv[1][0] == 'c') {
    double tot = 0;
    for (int i = 0; i < 14; i++) tot += imgpack_stat_cost[i];
    printf("%-16s %10s %10s %8s %7s\n", "part", "bytes", "decisions", "bits/dec", "share");
    for (int i = 0; i < 14; i++)
      printf("%-16s %10.0f %10u %8.3f %6.1f%%\n", imgpack_stat_name[i], imgpack_stat_cost[i] / 8, imgpack_stat_cnt[i],
             imgpack_stat_cnt[i] ? imgpack_stat_cost[i] / imgpack_stat_cnt[i] : 0.0, tot > 0 ? 100 * imgpack_stat_cost[i] / tot : 0.0);
    printf("%-16s %10.0f   (file %zu -> %zu bytes)\n", "total modelled", tot / 8, n, on);
  }
#else
  (void)stats;
#endif
  imgpack_free(out); free(d);
  return 0;
}
