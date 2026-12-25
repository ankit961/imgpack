# Tests

```sh
tests/run_all.sh PHOTO_DIR [SAMPLE_DIR]
```

`PHOTO_DIR` holds a few baseline JPEG photos; three is plenty. They are only read. `SAMPLE_DIR`
is optional: a folder of unrelated `.jpg` and `.png` images that adds variety. The script exits
with 0 only if every check passed. A full run at both levels takes forty minutes to an hour; the
max level under the sanitizers is the slow part.

## What you need

- a C compiler that supports the address, undefined-behaviour and thread sanitizers (clang or gcc);
- Python 3;
- `jpegtran`, `cjpeg` and `djpeg` (libjpeg-turbo) and ImageMagick's `magick`, used to build the
  test files; a variant whose tool is missing is skipped;
- optionally `cjxl` and `djxl` (libjxl) for the size comparison with JPEG XL;
- optionally, for PNGs from more writers: `sips` (macOS), and the Python packages Pillow and
  OpenCV (`pip install pillow opencv-python`).

## What it does

`run_all.sh` builds six binaries (release, address + undefined-behaviour sanitizers, thread
sanitizer, failing-allocation build, no-threads build, statistics build) and at each level runs
`stress.py` and `stress2.py` for JPEG, then `stress_png.py` and `stress2.py` again for PNG.

`stress.py` builds a set of JPEG test files from the photos and checks each one:

| Group | What is in it |
|---|---|
| the photos | each photo as given |
| awkward variants | EXIF and a large vendor segment added, restart markers every MCU row and every 3 MCUs, optimized Huffman tables, a second JPEG appended, 3 MB and 6 MB of data appended, grayscale, 4:2:2, 4:4:0, quality 50 and 100 |
| higher quality re-encodes | the photo decoded and saved again at quality 90, 95 (4:4:4) and 97 |
| must fall back to storing | progressive, arithmetic-coded, truncated, one byte flipped in the scan, an empty file, one byte, a bare SOI, a GIF, random data |
| tiny / odd sizes | crops of 1x1, 7x5, 8x8, 17x13, 33x9 and 250x3 pixels |
| unrelated images | everything in `SAMPLE_DIR`; PNGs are saved as JPEG at quality 75 and 92 |

For every file: pack, unpack and compare with the original; pack again with the sanitizer build
(which also unpacks its own output) and require no sanitizer report and the same packed bytes.
Then it damages packed files in six ways (a flipped bit, a changed byte, truncation, 16 random
bytes, a changed byte in the first 40, extra bytes at the end) and requires the sanitizer build
to reject each one cleanly or to produce the right file. It also prints the sizes next to
JPEG XL.

`stress_png.py` does the same for PNG:

| Group | What is in it |
|---|---|
| PNGs written with zlib | written by the script itself with Python's `zlib` module: levels 0 to 9 with the filtered and the default strategy, Huffman-only, RLE and fixed codes, memory levels 1 to 9, windows of 512 bytes to 32 KB, one IDAT chunk or many, extra chunks before and after, incompressible rows (stored blocks), long runs, sizes on either side of zlib's window slide |
| drawings | also written by the script: flat rectangles, a tile stamped a dozen times and a few specks, as RGB, RGBA, grey, 16-bit grey and RGB, palette and 1-bit images; a drawing above a photo; one flat colour; an interlaced drawing from ImageMagick |
| pictures that were JPEGs | written by the script: a picture in which every pixel is what libjpeg's colour conversion gives for some whole-number Y, Cb, Cr, as RGB and with an alpha channel; the same from a decoder whose green table differs in places; with sixty pixels changed afterwards; with many pixels clipped at 255; and with only its upper half made that way. Also two pieces of a photo as ImageMagick decodes it, one cut on the JPEG's block grid and one off it |
| PNGs from ImageMagick | each photo at several zlib levels, interlaced, 16-bit, grey, 4-bit grey, palette, with alpha |
| tiny / odd sizes | crops of 1x1, 7x5, 17x13, 33x9, 250x3 and 3x250 pixels, a 1-bit image |
| PNGs from other writers | `sips` (macOS ImageIO), Pillow at several settings, OpenCV; whichever are installed |
| PNGs written by a browser | the files in `tests/png_samples`: drawings saved from a Chromium canvas, which compresses with miniz instead of zlib |
| sample PNGs | the `.png` files in `SAMPLE_DIR`, as they are |
| PNG with other data | data appended, two PNGs back to back, a JPEG before or after, data in front |
| broken PNGs | cut off, a flipped byte, damaged compressed data with the checksum repaired, bytes after the stream, a wrong Adler-32, a filter type that does not exist, a bare signature, no IEND: all must be stored unchanged |

For every file: pack, unpack and compare; the sanitizer build as above; pack again three times
with each of the PNG modes (A, B, C) forced, through the environment variable `IMGPACK_PNG_MODE`,
restoring and comparing each; three more times with every band coded plainly, every band
coded as a drawing, and drawings under mode C (`IMGPACK_PNG_FLAT`); and once with no band
allowed to be coded as the Y, Cb, Cr of a JPEG (`IMGPACK_PNG_YCC=0`). With the statistics build
it also checks that

- every PNG the script wrote with zlib is reproduced from zlib's settings alone, with no
  corrections, and likewise the browser's PNGs from the miniz emulation. (If Python's `zlib`
  module is really zlib-ng, as on some Linux systems, that check is reported but not required.);
- the drawings are in fact coded as drawings;
- the four pictures that were JPEGs and must be recognized are coded as Y, Cb, Cr;
- bands are coded bit by bit at the max level, some with each of its two models, and never at
  the fast level.

Packed PNGs in each mode and of each band kind are then damaged in the same six ways, 690 files
in all; `IMGPACK_DAMAGE=N` in the environment makes that N times as many.

`tests/old_format` holds nine small synthetic PNGs and 40 files packed from them by earlier
releases, which the library must keep reading:

- 22 by the first release with PNG support (commit `152cb4e`), with each of its modes and with
  several bands. That release wrote a different PNG chunk (type 2);
- 18 by the second (commit `f92417d`), at the fast level (`name.r2-fast.imp`) and at the max
  level (`name.r2-max.imp`). Its max level had one pixel model, and it knew nothing of Y, Cb, Cr.

The script unpacks each of them with the release and the sanitizer builds, compares the result
with the PNG beside it, and damages five of them 30 times each.

`stress2.py` reuses the files of whichever script ran before it:

- the same packed bytes with 1 thread, 8 threads and the no-threads build, and exact restore
  whichever build unpacks;
- forced band counts of 2, 3, 7, 16 and 255 restore exactly;
- the thread sanitizer stays silent with 8 threads on 8 bands;
- with the failing-allocation build, each of the first 90 allocations is made to fail in turn,
  when packing and when unpacking: the run must either report "out of memory" or finish with
  the right result.

## Quick check

`./check_folder.sh DIR` (in the repository root) needs only a C compiler. It packs every JPEG and
PNG in a folder at both levels, restores it and confirms the result is identical.
