# imgpack

A lossless repacker for JPEG and PNG files. It makes an ordinary (baseline) JPEG about 20% smaller
and a PNG photo about 40% smaller, and gives back the identical file, byte for byte.

imgpack was built for one job: a phone takes photos, a server needs the exact original files, and
the upload is slow. Pack on the phone, send less, unpack on the server.

- **JPEG**: the picture is never decoded to pixels and compressed again. Only the last, lossless
  step of JPEG (Huffman coding) is replaced by a better one, and put back on the other side.
- **PNG**: the compression inside the PNG (deflate) is undone, the pixels are coded with a model
  made for pixels, and the unpacker redoes the deflate step exactly as the original program did
  it, so the same PNG file comes out, not just the same picture.
- **Anything else** (JPEG XL, WebP, HEIC, progressive JPEG, any other file) is stored unchanged.
  A JPEG XL file is already packed about as far as it goes: on the test images the general
  compressors xz and zstd made `.jxl` files 0.01% to 0.3% larger.

- One C file, `imgpack.c`, with no dependencies beyond pthreads (and those are optional).
- A command-line tool, an Android wrapper (JNI, usable from Java and Kotlin) and an iOS wrapper (Swift).
- Two levels: `fast`, and `max` for the smallest files.
- Multi-threaded. The packed bytes never depend on the thread count, the CPU or the operating system.
- Every input round-trips. A file that cannot be repacked exactly (progressive JPEG, damaged
  file, neither JPEG nor PNG) is stored unchanged inside the container.

## Results

### JPEG size

Three 3-megapixel phone photos (4:2:0, quality about 75 to 80), 1,389.7 KB in total:

| | Size | Against the JPEGs |
|---|---|---|
| Original JPEGs | 1,389.7 KB | |
| JPEG XL 0.11.1, lossless JPEG mode, effort 7 | 1,168.1 KB | 15.9% smaller |
| imgpack fast | 1,116.4 KB | 19.7% smaller |
| imgpack max | 1,084.3 KB | 22.0% smaller |

For scale, the same three photos decoded and saved in pixel-exact formats are far larger,
because those formats store the pixels rather than the compact numbers the JPEG holds: 10,917.9 KB
as PNG at maximum compression (7.9 times the JPEGs) and 6,767.4 KB as lossless WebP (4.9 times).

Other material from the test suite:

| | JPEG | JPEG XL | imgpack fast | imgpack max |
|---|---|---|---|---|
| 27 unrelated small images | 2,242.8 KB | 15.4% smaller | 17.2% smaller | 20.2% smaller |
| 12 MP image (4.70 MB) | 4,703.6 KB | 18.3% smaller | 20.4% smaller | 21.7% smaller |
| 48 MP image (10.77 MB) | 10,767.0 KB | 18.7% smaller | 20.3% smaller | 22.1% smaller |
| 9 photos re-saved at higher quality | 7,957.3 KB | 37.8% smaller | 46.4% smaller | 47.7% smaller |

The 12 MP and 48 MP images are enlarged copies of the test photos saved at high quality, standing
in for camera originals. Photos that were decoded and saved again at a higher quality shrink far
more than usual because double compression leaves a pattern that the model learns.

About 20% is close to the ceiling for exact repacking of a typical photo: roughly 40% of a packed
file is signs and low-order bits that nothing tried so far can predict.

### PNG size

The same three photos saved as PNG by different programs, each with its default settings:

| PNG written by | PNGs | imgpack | Saving | How it was repacked |
|---|---|---|---|---|
| Android (`Bitmap.compress`, Android 16) | 11,301.9 KB | 6,390.7 KB | 43.5% | zlib level 6 reproduced exactly |
| macOS ImageIO (`sips`) | 11,858.0 KB | 6,277.7 KB | 47.1% | zlib level 1 reproduced exactly |
| ImageMagick 7 (libpng) | 11,148.1 KB | 6,393.2 KB | 42.7% | zlib level 7 reproduced exactly |
| OpenCV 4.11 (`cv2.imwrite`) | 14,471.5 KB | 6,390.0 KB | 55.8% | zlib level 1, RLE, reproduced exactly |
| Pillow 11.3 (`Image.save`, zlib-ng) | 10,820.6 KB | 6,433.4 KB | 40.5% | not zlib: its choices are described (mode C) |
| Chromium 156 (`canvas.toBlob`; adds an alpha channel) | 15,350.1 KB | 6,428.5 KB | 58.1% | miniz reproduced exactly |

ffmpeg's PNG encoder is reproduced exactly as well; matplotlib and imageio write through Pillow
and behave like it.

The packed sizes are nearly the same whatever wrote the PNG, because what is stored is the pixels
plus a short recipe for the original compression. For comparison, the same pixels take 6,767.4 KB
as lossless WebP and 5,538.1 KB as lossless JPEG XL, but neither of those can give the PNG file
back, only the picture. (And the JPEGs these pixels came from are 1,389.7 KB: if a JPEG exists,
send the JPEG.)

Other PNGs from the test suite:

| | PNG | imgpack |
|---|---|---|
| 44 PNGs written with zlib at every level and strategy | 12,207.0 KB | 40.3% smaller |
| 33 ImageMagick PNGs (grey, palette, 16-bit, alpha, interlaced, ...) | 28,953.8 KB | 38.4% smaller |
| 12 sample PNGs (photos, textures, text, a microscope slide) | 3,420.2 KB | 29.8% smaller |
| 7 screenshots and drawings (macOS, Android, UI mock-ups) | 4,416.3 KB | 42.5% smaller |

Savings depend on the content: 40% to 55% for colour photos, 10% to 20% for grey photos and
textures (PNG already does well there), 25% to 50% for screenshots, and little for images of a
few hundred bytes.

### JPEG speed

Wall-clock time in milliseconds, best of 12 runs, on a 10-core Apple M4 that was also doing other
work. The 3 MP rows are the average of the three test photos.

| | JPEG XL | imgpack fast |
|---|---|---|
| Unpack 3 MP, one thread | 37 | 27 |
| Unpack 3 MP, all cores | 25 | 16 |
| Unpack 12 MP, one thread | 273 | 222 |
| Unpack 12 MP, all cores | 116 | 77 |
| Pack 3 MP, one thread | 62 | 36 |
| Pack 3 MP, all cores | 44 | 24 |
| Pack 12 MP, one thread | 453 | 355 |
| Pack 12 MP, all cores | 209 | 128 |

Because the machine was shared, treat the milliseconds as rough. CPU cycle counts, which load
barely affects, tell the same story: imgpack fast uses 0.69 times the cycles of JPEG XL to unpack
a 3 MP photo, 0.88 times for 12 MP and 0.81 times for 48 MP, and 0.62 and 0.94 times to pack.

The max level takes about ten times as long as fast.

### PNG speed

A PNG takes far more work than a JPEG, for two reasons: there are nine million bytes to code in a
3 MP image instead of the JPEG's few hundred thousand numbers, and the unpacker has to redo the
original deflate compression, which costs about what the program that wrote the PNG spent on it.
CPU work for one 3 MP photo on one thread, in millions of CPU cycles (best of three runs). A
million cycles is about a quarter of a millisecond on an idle core of the test machine, so these
are roughly 0.2 to 0.8 seconds; the machine was busy during the measurements, so no wall-clock
table is given.

| PNG written by | Pack | Unpack |
|---|---|---|
| macOS ImageIO (zlib level 1) | 910 | 760 |
| OpenCV (zlib level 1, RLE) | 930 | 710 |
| Chromium canvas (miniz, four bytes per pixel) | 1,450 | 980 |
| Pillow (zlib-ng level 6) | 2,050 | 1,780 |
| Android (zlib level 6) | 2,520 | 2,350 |
| ImageMagick (zlib level 7) | 3,320 | 3,060 |

Roughly 600 million of those cycles are the pixel coding, which is spread over the cores;
redoing the deflate step runs on one. A PNG saved at zlib level 9 takes about twice as long as
one saved at level 7. For comparison, the fast JPEG level needs 107 million cycles to pack and
77 to unpack a photo of the same size. Both levels code a PNG the same way; `max` only tries all
three ways of describing the deflate stream instead of picking by rule of thumb, and rarely
changes the result.

### Memory

Peak memory for a JPEG with all cores in use:

| | Pack, fast | Unpack, fast | Pack or unpack, max |
|---|---|---|---|
| 3 MP | 22 MB | 16 MB | 24 MB |
| 12 MP | 76 MB | 61 MB | 111 MB |
| 48 MP | 250 MB | 198 MB | 314 MB |

That is about 3 MB per megapixel for the image itself, plus the input and output buffers, plus
per thread about 4 MB when packing at the fast level, 2 MB when unpacking, or 13 MB at the max level.

A PNG needs about four times its uncompressed pixel data to pack and three times to unpack:
54 to 62 MB to pack and 36 to 42 MB to unpack a 3 MP RGB image, 83 and 49 MB with an alpha
channel.

## Build

```sh
make                       # builds ./imgpack
```

or directly:

```sh
cc -O2 -o imgpack imgpack.c imgpack_cli.c -lpthread
```

Add `-DIMGPACK_NO_THREADS` where pthreads is missing and `-DIMGPACK_NO_SIMD` to force the plain C
code path. Build with optimization (`-O2`); the NEON (64-bit ARM) and SSE2 (x86-64) paths are
selected automatically and produce the same bytes as plain C.

## Command line

```sh
imgpack c photo.jpg photo.imp          # pack, fast level
imgpack c photo.jpg photo.imp -l 2     # pack, max level
imgpack d photo.imp photo.jpg          # unpack
imgpack c scan.png scan.imp            # a PNG works the same way
imgpack d scan.imp scan.png
```

The packed file does not record a name or a type: unpack to whatever name the original had.

| Option | Meaning |
|---|---|
| `-l 1` or `-l 2` | level when packing: 1 fast (default), 2 max |
| `-t N` | use at most N threads (default: one per core) |
| `-n` | skip the built-in self-check when packing |

When packing, the tool unpacks the result in memory and compares it with the input before
writing anything, which about doubles the time; `-n` turns that off. Exit code 0 means success,
1 means the input of `d` is damaged or not an imgpack file, 2 is any other error.

`check_folder.sh` packs every JPEG and PNG in a folder at both levels, restores each one, confirms
the restored file is identical, and prints the sizes, next to JPEG XL for the JPEGs when `cjxl` is
installed. The files are only read.

```sh
./check_folder.sh /path/to/photos
```

## C API

```c
#include "imgpack.h"

uint8_t *packed = NULL, *restored = NULL;
size_t packed_len = 0, restored_len = 0;

/* file: the bytes of a JPEG or a PNG. level, threads (0 = one per core), verify (nonzero = unpack and compare before returning) */
if (imgpack_compress(file, file_len, &packed, &packed_len, IMGPACK_FAST, 0, 0) == IMGPACK_OK) {
    /* upload packed[0 .. packed_len) */
}

if (imgpack_decompress(packed, packed_len, &restored, &restored_len, 0) == IMGPACK_OK) {
    /* restored[0 .. restored_len) is the original file; its CRC-32 has been checked */
}

imgpack_free(packed);
imgpack_free(restored);
```

Return codes are `IMGPACK_OK`, `IMGPACK_ERR_MEMORY`, `IMGPACK_ERR_DAMAGED` (unpack only) and
`IMGPACK_ERR_ARGS`. `imgpack_original_size()` reads the original length from a packed file. The
library is thread-safe: any number of calls may run at the same time. See `imgpack.h`.

## Android

1. In the app module's `build.gradle`, inside `android { }`:

   ```gradle
   externalNativeBuild { cmake { path "<path to>/imgpack/android/CMakeLists.txt" } }
   ```

2. Copy `android/ImgPack.java` into the app as `src/main/java/imgpack/ImgPack.java`. The package
   name must stay `imgpack`, because the native library looks the class up by name.

```kotlin
// off the main thread; fileBytes is a JPEG or a PNG as it is on disk
val packed: ByteArray? = imgpack.ImgPack.compress(fileBytes, imgpack.ImgPack.FAST, 0, false)
val original: ByteArray? = imgpack.ImgPack.decompress(packed, 0)   // null if damaged
```

Pass the file's own bytes. A `Bitmap` compressed to PNG just for the upload gains nothing over
sending the camera's JPEG, which is a seventh of the size to begin with.

## iOS

Add `imgpack.c`, `imgpack.h` and `ios/ImgPack.swift` to the app target and put
`#include "imgpack.h"` in the bridging header.

```swift
// off the main thread; fileData is a JPEG or a PNG as it is on disk
let packed = ImgPack.compress(fileData)                    // Data?, fast level
let original = packed.flatMap { ImgPack.decompress($0) }   // nil if damaged
```

## How it works

### JPEG

1. Undo the JPEG's Huffman coding to get the quantized DCT coefficients, the whole numbers the
   file really stores.
2. Split the image into horizontal bands. Each band is coded on its own, so bands run on
   separate cores. The number of bands depends only on the image size and the level.
3. In each band, go block by block. For every number, a model estimates how likely each outcome
   is from what has already been coded: the neighbouring blocks, the numbers beside it in the
   same block, how many nonzero numbers are still to come. The top row and left column of a
   block are predicted from the neighbour's touching row of pixels, and the block's brightness
   (DC) from the neighbours' borders.
4. A coder turns those estimates into bytes at close to the theoretical cost. The fast level
   codes a coefficient's size as one 16-way symbol with an rANS coder; the max level codes every
   decision as a single bit with about ten blended estimates and a binary arithmetic coder.
5. The unpacker runs the same model in reverse, re-applies the file's own Huffman tables, and
   checks a CRC-32 of the whole original file.

### PNG

A PNG stores its pixels as rows of bytes, each row passed through one of five simple filters, and
the result compressed with deflate, nearly always by the zlib library.

1. Inflate the PNG's image data, noting every choice the compressor made: where it copied an
   earlier string (a match) and where it stored a byte as it is (a literal), and where its blocks
   begin and end.
2. Undo the row filters to get the pixel bytes, and code them with a pixel model: each byte is
   predicted from the bytes to its left and above (and from the colour channel before it), and
   the distance from the prediction is coded with the same adaptive tables and rANS coder as the
   fast JPEG level. The image is split into bands of rows that run on separate cores.
3. Record how to redo the compression. Three ways, and the packer keeps the smallest:
   - **A, zlib's own choices.** The library contains a step-for-step re-implementation of zlib's
     compressor. The packer finds the settings (level, strategy, memory level, window) whose
     choices agree with the PNG's, and stores just those settings, a few bytes, plus a list of
     any places where the stream differs. PNGs from libpng, Android, Apple's ImageIO, OpenCV
     and ImageMagick are reproduced with an empty list (a macOS screenshot needed 26 bytes).
     The same is done for miniz at its fastest setting, which is what Chromium-based browsers
     use when a page saves a canvas as PNG.
   - **C, the choices described.** For a PNG that zlib did not write (Pillow uses zlib-ng, for
     example), both sides search the pixel data for repeated strings the way a compressor would,
     and each of the PNG's choices is coded against that search: nearly always "the longest
     match found, at full length", which costs almost nothing.
   - **B, literals and matches as they are.** Only the bytes the PNG stored as literals go through
     the pixel model; its matches are coded explicitly. Best for drawings and screenshots, where
     copying earlier pixels beats predicting them.
4. The unpacker decodes the pixels, re-applies the row filters, redoes the deflate compression
   from the recipe, cuts the result into the original IDAT chunks, and checks a CRC-32 of the
   whole file. Everything else in the PNG (header, colour profile, text, the chunk layout) is kept
   as it is.

Before accepting any of this, the packer rebuilds the compressed stream from its own recipe and
compares it with the original. A PNG it cannot reproduce is stored unchanged.

More detail:

- [docs/ALGORITHM.md](docs/ALGORITHM.md) describes both JPEG levels and the PNG method: the contexts, the maths and the design notes.
- [docs/FORMAT.md](docs/FORMAT.md) describes the packed file.
- [explainer/](explainer/) is an interactive page that walks through the JPEG algorithm on a real
  photo patch, running the fast level's model in the browser. Serve the folder and open it:

  ```sh
  cd explainer && python3 -m http.server 8000      # then open http://localhost:8000
  ```

## Testing

`tests/run_all.sh` builds a release build, an address and undefined-behaviour sanitizer build, a
thread sanitizer build, a failing-allocation build, a no-threads build and a statistics build, and
runs the suite, JPEG and PNG, at both levels. See [tests/README.md](tests/README.md).

```sh
tests/run_all.sh /path/to/a/few/photos [/path/to/other/images]
```

What the current code passed, with three photos and fifteen other images as input (98 JPEG and
123 PNG test files per level):

- every file restored byte for byte, at both levels, with the sanitizers clean; for the PNGs
  also with each of the three modes forced in turn;
- every PNG the test wrote with zlib (all ten levels, five strategies, several memory levels
  and window sizes) reproduced from the settings alone, with no corrections; the same for a
  further 1,100 PNGs written with zlib at random settings, sizes and chunkings; and the same for
  eleven PNGs saved from a Chromium canvas (miniz), from one pixel to twelve megapixels;
- the same packed bytes with 1 thread, 8 threads and the no-threads build, and with every forced
  band count tried;
- thread sanitizer clean with 8 threads on 8 bands;
- 828 deliberately damaged packed files: each one rejected cleanly or unpacked to the right
  file, with no crash and no hang;
- 1,440 forced out-of-memory failures: each one reported or survived, with no crash and no wrong file;
- identical packed bytes from the NEON build on 64-bit ARM, the SSE2 build on x86-64 and the
  plain C build, and on an Android 16 (arm64) emulator, where the Java wrapper also round-tripped
  JPEGs and PNGs, including PNGs written by Android itself.

## Limits and status

- **Baseline JPEG and PNG only.** Progressive and arithmetic-coded JPEGs are stored unchanged, so
  they travel safely and gain nothing. The same goes for JPEG XL, WebP, HEIC and every other
  format, and for images above about 170 megapixels.
- **A PNG is slow to unpack if it was slow to make.** The unpacker redoes the original deflate
  compression. A PNG saved at zlib level 9 takes about as long to unpack as it took to compress.
- **PNGs from unusual compressors may gain less.** A PNG written by zlib, or by miniz at its
  fastest setting, is rebuilt from a few bytes of settings. One written by something else
  (zlib-ng, libdeflate, zopfli, a hand-written encoder) has its compression choices described
  one by one, which works well for compressors that search the way zlib does and less well the
  further they stray. Tried so far: zlib, zlib-ng (through Pillow) and miniz (through Chromium).
- **In an animated PNG only the first frame is repacked**; the others are kept as they are.
- **Both ends need the library.** A packed file is not a picture until it is unpacked.
- **The format carries a version tag** (`IMP4`). A change to the model changes the tag; there is
  no promise yet that later versions will read today's files, so do not use it for archives.
- **Not yet measured on phone hardware.** The timings above come from one Apple-silicon Mac. On
  Android the code has run on an emulator only. For iOS it compiles, and the Swift wrapper has run
  on macOS. The 32-bit ARM build compiles and has not been run.
- **The x86-64 path was checked for correctness under Apple's Rosetta translator**, not timed on
  a real x86 server.
- **Unpacking untrusted data**: the unpacker checks its input and has been through the damaged-file
  tests above, but it has not been fuzzed at scale.

## Repository layout

| Path | What it is |
|---|---|
| `imgpack.c`, `imgpack.h` | the library |
| `imgpack_cli.c` | the command-line tool |
| `android/` | CMake build, JNI glue and the Java class |
| `ios/` | the Swift wrapper |
| `check_folder.sh` | try it on a folder of JPEGs and PNGs |
| `tests/` | the stress tests, and three small PNGs saved from a browser canvas |
| `docs/` | algorithm and file format |
| `explainer/` | interactive walk-through |
| `LICENSE` | the MIT license |

## Credits

The ideas are established ones, combined:

- block-edge prediction and band threading as in Dropbox's Lepton, after Lakhani's DCT edge prediction;
- context mixing as in the PAQ and lpaq family (Mahoney);
- adaptive multi-symbol probability tables as in AV1;
- rANS (Duda), with word-wise renormalization and interleaved states as in Giesen's ryg_rans;
- for PNG: the median predictor of JPEG-LS (LOCO-I, Weinberger, Seroussi and Sapiro); restoring a
  deflate stream by recomputing the compressor's choices and noting the differences, as in
  precomp and preflate (Schnaader, Steinke); and zlib itself (Gailly and Adler), whose compressor
  is followed step for step.

Comparisons use libjxl 0.11.1 (`cjxl --lossless_jpeg=1 -e 7` for JPEGs, `cjxl -d 0 -e 7` for
pixels) and libwebp 1.6.0 (`cwebp -lossless -z 6`).

## License

MIT. See [LICENSE](LICENSE).
