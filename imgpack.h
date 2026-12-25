/* imgpack.h -- lossless repacker for JPEG and PNG files
 *
 * Makes a baseline JPEG or a PNG smaller; the unpacked result is the identical file, byte for byte.
 * Thread-safe: any number of calls may run at the same time.
 *
 * Peak memory for a JPEG, measured on a Mac with all cores in use:
 *   fast level: about 75 MB to pack a 12-megapixel photo and 60 MB to unpack it; 250 and 200 MB for 48 megapixels
 *   max level:  about 110 MB for 12 megapixels and 315 MB for 48, packing or unpacking
 * That is 3 MB per megapixel for the image itself, plus the input and output buffers, plus per
 * thread about 4 MB when packing at the fast level (2 MB when unpacking) or 13 MB at the max level.
 * For a PNG: about four times its uncompressed pixel data plus the file itself to pack (60 to
 * 75 MB for a 3-megapixel RGB image), three times to unpack; at the max level about 17 MB more
 * for every band being coded at once (125 and 100 MB for that image).
 * If memory runs short while packing, the file is stored unchanged inside the container (still a
 * valid result).
 */
#ifndef IMGPACK_H
#define IMGPACK_H
#include <stddef.h>
#include <stdint.h>
#ifdef __cplusplus
extern "C" {
#endif

#define IMGPACK_OK 0
#define IMGPACK_ERR_MEMORY 1    /* not enough memory; nothing was produced */
#define IMGPACK_ERR_DAMAGED 2   /* unpack only: the input is not an intact imgpack file */
#define IMGPACK_ERR_ARGS 3      /* bad arguments, or input of 4 GB or more */

#define IMGPACK_FAST 1          /* quick to pack and to unpack */
#define IMGPACK_MAX 2           /* smallest files, several times the CPU work */

/* Pack a file (a JPEG or a PNG). Any input is accepted: what cannot be repacked is stored as is.
   On IMGPACK_OK, *out is a new buffer of *out_len bytes; release it with imgpack_free.
   level:   IMGPACK_FAST or IMGPACK_MAX. Unpacking needs no level: the file records it.
   threads: 0 = one per CPU core, n = at most n. The output bytes never depend on this.
   verify:  nonzero = unpack the result in memory and compare with the input before returning
            (about doubles the time). If the comparison fails the input is stored unchanged. */
int imgpack_compress(const uint8_t *in, size_t in_len, uint8_t **out, size_t *out_len, int level, int threads, int verify);

/* Unpack. On IMGPACK_OK, *out holds the original file exactly; its CRC-32 has been checked. */
int imgpack_decompress(const uint8_t *in, size_t in_len, uint8_t **out, size_t *out_len, int threads);

void imgpack_free(uint8_t *p);

/* Length of the original file recorded in a packed file, or 0 if `in` is not a imgpack file. */
size_t imgpack_original_size(const uint8_t *in, size_t in_len);

#ifdef __cplusplus
}
#endif
#endif
