# imgpack

A lossless repacker for JPEG and PNG files. It makes an ordinary (baseline) JPEG about 20% smaller
and a PNG photo 40 to 70% smaller, and gives back the identical file, byte for byte.

imgpack was built for one job: a phone takes photos, a server needs the exact original files, and
the upload is slow. Pack on the phone, send less, unpack on the server.

- **JPEG**: the picture is never decoded to pixels and compressed again. Only the last, lossless
  step of JPEG (Huffman coding) is replaced by a better one, and put back on the other side.
- **PNG**: the compression inside the PNG (deflate) is undone, the pixels are coded with a model
  made for pixels, and the unpacker redoes the deflate step exactly as the original program did
  it, so the same PNG file comes out, not just the same picture. A PNG whose picture was a
  JPEG once is recognized by its pixels and coded as the numbers the JPEG held, which makes it
  about a fifth smaller again. On the test images the max level comes out smaller than lossless
  JPEG XL, at its default effort and at its slow effort 9, and than lossless WebP, for photos,
  screenshots and drawings alike (see Results).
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

| PNG written by | PNGs | imgpack fast | imgpack max | How it was repacked |
|---|---|---|---|---|
| Android (`Bitmap.compress`, Android 16) | 11,301.9 KB | 4,930.8 KB (56.4% smaller) | 4,418.0 KB (60.9%) | zlib level 6 reproduced exactly |
| macOS ImageIO (`sips`) | 11,858.0 KB | 5,881.8 KB (50.4%) | 5,211.7 KB (56.0%) | zlib level 1 reproduced exactly |
| ImageMagick 7 (libpng) | 11,148.1 KB | 4,933.4 KB (55.7%) | 4,420.6 KB (60.3%) | zlib level 7 reproduced exactly |
| OpenCV 4.11 (`cv2.imwrite`) | 14,471.5 KB | 4,930.1 KB (65.9%) | 4,417.4 KB (69.5%) | zlib level 1, RLE, reproduced exactly |
| Pillow 11.3 (`Image.save`, zlib-ng) | 10,820.6 KB | 4,973.5 KB (54.0%) | 4,460.7 KB (58.8%) | not zlib: its choices are described (mode C) |
| Chromium 156 (`canvas.toBlob`; adds an alpha channel) | 15,350.1 KB | 5,934.7 KB (61.3%) | 5,253.2 KB (65.8%) | miniz reproduced exactly |

ffmpeg's PNG encoder is reproduced exactly as well; matplotlib and imageio write through Pillow
and behave like it.

How the PNG was compressed hardly matters to the packed size, because what is stored is the
pixels plus a short recipe for the original compression. What matters is the pixels. These
photos were JPEGs, and Android, ImageMagick, OpenCV and Pillow all decode a JPEG with
libjpeg-turbo: their pixels still show it, imgpack codes the brightness and the two colour values
the JPEG held instead of red, green and blue, and the result is 18% smaller than it would
otherwise be, at either level. ImageIO and Chromium decode the same JPEG to slightly different
pixels that do not show it in the same way. (And the JPEGs themselves are 1,389.7 KB: if a JPEG
exists, send the JPEG.)

Savings depend on the content: about 40 to 65% for colour photos at the fast level and four to
six points more at max, 15 to 20% for grey photos and textures (PNG already does well there), 50
to 90% for screenshots and drawings, and little for images of a few hundred bytes.

### PNG against lossless JPEG XL and WebP

JPEG XL and WebP have lossless modes that store the pixels of a picture. They cannot give the
PNG file back, only an image with the same pixels, so they do not replace imgpack where the exact
file matters. They are the natural yardstick for how well the pixels are coded, though. Sizes in
KB for 31 test images; imgpack's include everything needed to rebuild the PNG file.

| | PNG | imgpack fast | imgpack max | JPEG XL, effort 7 | JPEG XL, effort 9 | WebP, `-z 6` | WebP, `-z 9` |
|---|---|---|---|---|---|---|---|
| 3 phone photos, 3 MP (decoded JPEGs) | 11,148.1 | 4,933.4 | 4,420.6 | 5,538.1 | 5,395.2 | 6,767.4 | 6,729.5 |
| 3 photos scaled to 1024 x 768 | 3,247.0 | 1,862.0 | 1,710.1 | 1,770.1 | 1,748.2 | 2,083.7 | 2,051.9 |
| 5 other colour photos (2 are decoded JPEGs) | 2,621.4 | 1,495.4 | 1,398.1 | 1,555.8 | 1,544.8 | 1,654.4 | 1,623.6 |
| 5 grey photos and textures | 831.7 | 697.3 | 665.4 | 688.5 | 681.6 | 755.4 | 733.2 |
| 1 scanned text | 42.7 | 39.1 | 37.4 | 39.9 | 39.4 | 43.1 | 41.3 |
| 2 screenshots (macOS, Android) | 4,218.2 | 2,122.1 | 1,846.6 | 2,568.5 | 2,194.4 | 2,550.9 | 2,442.4 |
| 6 drawings, charts and UI mock-ups | 882.4 | 97.4 | 90.4 | 234.6 | 155.2 | 96.3 | 92.1 |
| 3 palette images | 529.7 | 432.1 | 353.4 | 519.3 | 498.4 | 488.7 | 479.5 |
| 3 others (alpha, 4-bit grey, a mask) | 917.2 | 534.8 | 484.2 | 499.2 | 491.6 | 604.1 | 574.5 |
| **all 31** | 24,438.4 | 12,213.6 | 11,006.2 | 13,414.0 | 12,748.8 | 15,044.1 | 14,768.0 |

- **imgpack max** is smaller than JPEG XL at effort 9 in every group and on every one of the 31
  images: 13.7% overall (17.9% against the default effort 7). The margin depends on the picture.
  It is 18% on the phone photos and 22 and 28% on two of the other colour photos, because those
  five are decoded JPEGs and imgpack codes what the JPEG held; 16% on screenshots and 42% on
  drawings; but only 1.5 to 5% on photos that were never JPEGs or were scaled afterwards, and
  next to nothing (0.1 and 0.2%) on a brick texture and a 4-bit grey image. It is smaller than
  WebP in every group too.
- The phone photos here are the ImageMagick PNGs of the table above. On the same photos as
  ImageIO and Chromium decode them, which imgpack does not recognize as JPEGs, the max level is
  1 to 3% smaller than JPEG XL at effort 9 run on those pixels.
- **imgpack fast** is 8.9% smaller than JPEG XL's default overall and 4.2% smaller than effort 9.
  That is the decoded JPEGs (9% smaller than effort 9 on the phone photos), screenshots and
  drawings; on photos that were not JPEGs it is 1 to 9% larger than effort 9, and 17% larger
  on a grey picture of the moon. It is 19% smaller than WebP's default.
- Not in this table: 16-bit photographs. On two with real 16-bit detail JPEG XL is 1 and 7%
  smaller than imgpack max (see Limits).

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
CPU work for one 3 MP photo on one thread, in millions of CPU cycles (best of five runs at the
fast level, of two at max). A million cycles is about a quarter of a millisecond on an idle core
of the test machine; the machine was busy during the measurements, so no wall-clock table is given.

| PNG written by | Pack, fast | Unpack, fast | Pack, max | Unpack, max |
|---|---|---|---|---|
| macOS ImageIO (zlib level 1) | 1,240 | 1,090 | 10,910 | 7,900 |
| OpenCV (zlib level 1, RLE) | 1,230 | 1,000 | 12,350 | 6,440 |
| Chromium canvas (miniz, four bytes per pixel) | 1,770 | 1,340 | 14,740 | 8,870 |
| Pillow (zlib-ng level 6) | 2,330 | 2,090 | 8,550 | 7,540 |
| Android (zlib level 6) | 2,840 | 2,670 | 10,810 | 8,090 |
| ImageMagick (zlib level 7) | 3,610 | 3,370 | 11,540 | 8,780 |

At the fast level roughly 950 million of those cycles are the pixel coding, which is spread over
the cores; redoing the deflate step runs on one. A PNG saved at zlib level 9 takes about twice as
long as one saved at level 7. Recognizing a decoded JPEG costs nothing measurable: finding the
three numbers behind each pixel takes about what is saved by coding them more simply.

The max level spends 5,400 to 7,500 million cycles more on the pixels when unpacking and 6,000
to 13,000 million more when packing, where it also tries all three ways of describing the deflate
stream; the pixel work is spread over the cores. Its second pixel model costs the photos that
are not decoded JPEGs (the ImageIO and Chromium rows) about a quarter more time than the first
model did, in both directions. A band that is not a photograph is coded with both models when
packing, so screenshots, drawings and grey images take 40 to 80% longer to pack than they would
with one: a 5.6-megapixel screenshot takes 26,700 million cycles to pack and 5,400 to unpack.

For comparison, on the same photos and one thread: JPEG XL takes 14,600 million cycles to encode
at effort 7 and 75,600 at effort 9, and 1,300 to 1,500 to decode; WebP takes 4,500 to encode at
its default and 40,300 at its slowest setting, and 170 to decode. So imgpack fast packs four to
twelve times faster than JPEG XL's default encodes, and imgpack max takes from three fifths of
its time to about the same, which is five to nine times faster than effort 9. Unpacking is the
other way round: the fast level takes from three quarters of the time of JPEG XL's decoder to
two and a half times as long, depending on the PNG's zlib level, and the max level about four
and a half to six times as long, because its coder does the same work in both directions.

Use the fast level on a phone. The max level suits places where bytes matter more than seconds.
For scale, the fast JPEG level needs 107 million cycles to pack and 77 to unpack a photo of the
same size.

### Memory

Peak memory for a JPEG with all cores in use:

| | Pack, fast | Unpack, fast | Pack or unpack, max |
|---|---|---|---|
| 3 MP | 22 MB | 16 MB | 24 MB |
| 12 MP | 76 MB | 61 MB | 111 MB |
| 48 MP | 250 MB | 198 MB | 314 MB |

That is about 3 MB per megapixel for the image itself, plus the input and output buffers, plus
per thread about 4 MB when packing at the fast level, 2 MB when unpacking, or 13 MB at the max level.

A PNG at the fast level needs about four times its uncompressed pixel data to pack and three
times to unpack: 62 to 75 MB to pack and 34 to 40 MB to unpack a 3 MP RGB image (the upper end
for a decoded JPEG, whose bands are kept twice while they are packed), 91 and 48 MB with an alpha
channel. The max level adds about 17 MB for every band being coded at once (one per thread, and
at most one per 2 MB of pixel data): 116 to 127 MB to pack and about 100 MB to unpack the same
image, which has four bands; 158 and 129 MB with an alpha channel.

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
2. Undo the row filters to get the pixel bytes, and code them. The image is split into bands of
   rows that run on separate cores, and each band is coded in the way that suits it:
   - **Byte by byte**, for photographs. Each byte is predicted from the bytes to its left and
     above and from the colour channel before it, and the distance from the prediction is coded
     with the same adaptive tables and rANS coder as the fast JPEG level. A second, adaptive
     prediction (a weighted sum of eleven neighbouring differences whose weights keep learning)
     is not used as the prediction but as a hint: where it lies relative to the first tells the
     coder how large a miss to expect and in which direction.
   - **As a drawing**, for screenshots, charts and flat artwork. Each pixel is a token: the same
     as a neighbour, a colour seen before (a cache of 256), a run copied from further back, or,
     failing all of those, coded byte by byte as above.
   - **Bit by bit**, at the max level. Every decision about a byte is a single bit estimated
     from sixteen contexts that are blended, as in the max JPEG level. Photographs get a third
     prediction to measure from: a weighted sum of up to twenty neighbouring differences whose
     weights are the least-squares fit to everything the band has shown so far. Flat pictures
     keep the first prediction; the packer tries both there.

   A band of **a picture that was a JPEG** is treated specially before any of this. A JPEG
   decoder turns three whole numbers per pixel (brightness and two colour values) into red,
   green and blue, and only a quarter of all colours can come out of that. Where every pixel of
   a band is one of them, the three numbers that went in are coded in place of the three that
   came out: no bits are spent on colours that cannot occur, and the two colour planes are smooth
   and nearly free. This works for JPEGs decoded by libjpeg or libjpeg-turbo, which covers
   Android and most desktop software.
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
     the pixel model; its matches are coded explicitly. Sometimes best for palette images and
     repeated patterns.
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
143 PNG test files per level):

- every file restored byte for byte, at both levels, with the sanitizers clean; for the PNGs
  also with each of the three modes forced in turn, with every band coded plainly, as a drawing,
  and as a drawing under mode C, and with the route for decoded JPEGs switched off;
- every PNG the test wrote with zlib (all ten levels, five strategies, several memory levels
  and window sizes) reproduced from the settings alone, with no corrections; the same for a
  further 1,100 PNGs written with zlib at random settings, sizes and chunkings; and the same for
  thirteen PNGs saved from a Chromium canvas (miniz), up to twelve megapixels;
- the test's pictures that were JPEGs coded as Y, Cb, Cr, including one from a decoder whose
  green table differs and one with pixels changed afterwards; bands coded with each of the max
  level's two models;
- 40 files packed by the two earlier releases with PNG support unpacked to the right PNGs, and
  so did 119 sample PNGs packed by the last release at each level. With the route for decoded
  JPEGs switched off, the fast level still writes byte for byte what that release wrote, and
  JPEG output has not changed since the first release;
- the same packed bytes with 1 thread, 8 threads and the no-threads build, and with every forced
  band count tried;
- thread sanitizer clean with 8 threads on 8 bands;
- 1,728 deliberately damaged packed files, and 17,940 more in a longer run of the PNG test
  (`IMGPACK_DAMAGE=13`): each one rejected cleanly or unpacked to the right file, with no crash
  and no hang;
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
- **16-bit PNGs are modelled a byte at a time.** They shrink, but on photographs with real
  16-bit detail lossless JPEG XL is up to 7% smaller than the max level.
- **Decoded JPEGs are recognized only from libjpeg-style decoders** (libjpeg, libjpeg-turbo and
  what is built on them, such as Android's bitmap decoder, ImageMagick, OpenCV and Pillow), and
  only if the pixels were not changed afterwards. A photo decoded by Apple's ImageIO, drawn
  through a browser canvas, resized or edited is coded as ordinary pixels. And what is recovered
  is the three numbers per pixel, not the JPEG: the JPEG file itself is still several times
  smaller than any such PNG.
- **In an animated PNG only the first frame is repacked**; the others are kept as they are.
- **Both ends need the library.** A packed file is not a picture until it is unpacked.
- **The format carries a version tag** (`IMP4`). There is no promise yet that later versions
  will read today's files, so do not use it for archives. So far nothing has been dropped: the
  PNG coding was replaced once, under a new chunk number, and extended once, with new kinds of
  band, and files packed by both earlier releases still unpack.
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
| `tests/` | the stress tests, three small PNGs saved from a browser canvas, and files packed by earlier releases that must keep unpacking |
| `docs/` | algorithm and file format |
| `explainer/` | interactive walk-through |
| `LICENSE` | the MIT license |

## Credits

The ideas are established ones, combined:

- block-edge prediction and band threading as in Dropbox's Lepton, after Lakhani's DCT edge prediction;
- context mixing as in the PAQ and lpaq family (Mahoney);
- adaptive multi-symbol probability tables as in AV1;
- rANS (Duda), with word-wise renormalization and interleaved states as in Giesen's ryg_rans;
- for PNG: the median predictor of JPEG-LS (LOCO-I, Weinberger, Seroussi and Sapiro); an adaptive
  linear predictor trained by normalized least mean squares, long used in lossless audio and
  image coders, here as a context instead of as the prediction; a least-squares fitted
  prediction, as in Meyer and Tischer's TMW and Glicbawls and in paq8px, here one fit with a long
  memory, solved a step at a time in whole numbers; telling a decoded JPEG by its pixels, the
  starting point of work on JPEG compression history (Fan and de Queiroz; Neelamani and
  others), here used to code what the JPEG held; for drawings, neighbour-equal
  tokens, a colour cache and copies measured in pixels, as in lossless WebP; restoring a deflate
  stream by recomputing the compressor's choices and noting the differences, as in precomp and
  preflate (Schnaader, Steinke); and zlib itself (Gailly and Adler), whose compressor is followed
  step for step.

Comparisons use libjxl 0.11.1 (`cjxl --lossless_jpeg=1 -e 7` for JPEGs, `cjxl -d 0` at `-e 7`,
its default effort, and at `-e 9` for pixels) and libwebp 1.6.0 (`cwebp -lossless` at `-z 6`,
its default, and at `-z 9`).

## License

MIT. See [LICENSE](LICENSE).
