# imgpack

A lossless JPEG repacker. It makes an ordinary (baseline) JPEG about 20% smaller and gives back
the identical file, byte for byte.

imgpack was built for one job: a phone takes photos, a server needs the exact original files, and
the upload is slow. Pack on the phone, send less, unpack on the server. The picture is never
decoded to pixels and compressed again. Only the last, lossless step of JPEG (Huffman coding) is
replaced by a better one, and put back on the other side.

- One C file, `imgpack.c`, with no dependencies beyond pthreads (and those are optional).
- A command-line tool, an Android wrapper (JNI, usable from Java and Kotlin) and an iOS wrapper (Swift).
- Two levels: `fast`, and `max` for the smallest files.
- Multi-threaded. The packed bytes never depend on the thread count, the CPU or the operating system.
- Every input round-trips. A file that cannot be repacked exactly (progressive JPEG, damaged
  file, not a JPEG at all) is stored unchanged inside the container.

## Results

### Size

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

### Speed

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

### Memory

Peak memory with all cores in use:

| | Pack, fast | Unpack, fast | Pack or unpack, max |
|---|---|---|---|
| 3 MP | 22 MB | 16 MB | 24 MB |
| 12 MP | 76 MB | 61 MB | 111 MB |
| 48 MP | 250 MB | 198 MB | 314 MB |

That is about 3 MB per megapixel for the image itself, plus the input and output buffers, plus
per thread about 4 MB when packing at the fast level, 2 MB when unpacking, or 13 MB at the max level.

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
```

| Option | Meaning |
|---|---|
| `-l 1` or `-l 2` | level when packing: 1 fast (default), 2 max |
| `-t N` | use at most N threads (default: one per core) |
| `-n` | skip the built-in self-check when packing |

When packing, the tool unpacks the result in memory and compares it with the input before
writing anything, which about doubles the time; `-n` turns that off. Exit code 0 means success,
1 means the input of `d` is damaged or not an imgpack file, 2 is any other error.

`check_folder.sh` packs every JPEG in a folder at both levels, restores each one, confirms the
restored file is identical, and prints the sizes next to JPEG XL when `cjxl` is installed. The
photos are only read.

```sh
./check_folder.sh /path/to/photos
```

## C API

```c
#include "imgpack.h"

uint8_t *packed = NULL, *restored = NULL;
size_t packed_len = 0, restored_len = 0;

/* level, threads (0 = one per core), verify (nonzero = unpack and compare before returning) */
if (imgpack_compress(jpeg, jpeg_len, &packed, &packed_len, IMGPACK_FAST, 0, 0) == IMGPACK_OK) {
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
// off the main thread
val packed: ByteArray? = imgpack.ImgPack.compress(jpegBytes, imgpack.ImgPack.FAST, 0, false)
val original: ByteArray? = imgpack.ImgPack.decompress(packed, 0)   // null if damaged
```

## iOS

Add `imgpack.c`, `imgpack.h` and `ios/ImgPack.swift` to the app target and put
`#include "imgpack.h"` in the bridging header.

```swift
// off the main thread
let packed = ImgPack.compress(jpegData)                    // Data?, fast level
let original = packed.flatMap { ImgPack.decompress($0) }   // nil if damaged
```

## How it works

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

More detail:

- [docs/ALGORITHM.md](docs/ALGORITHM.md) describes both levels, the contexts, the maths and the design notes.
- [docs/FORMAT.md](docs/FORMAT.md) describes the packed file.
- [explainer/](explainer/) is an interactive page that walks through the algorithm on a real
  photo patch, running the fast level's model in the browser. Serve the folder and open it:

  ```sh
  cd explainer && python3 -m http.server 8000      # then open http://localhost:8000
  ```

## Testing

`tests/run_all.sh` builds a release build, an address and undefined-behaviour sanitizer build, a
thread sanitizer build, a failing-allocation build and a no-threads build, and runs the suite at
both levels. See [tests/README.md](tests/README.md).

```sh
tests/run_all.sh /path/to/a/few/photos [/path/to/other/images]
```

What the current code passed, with three photos and fifteen other images as input (98 test files
per level):

- every file restored byte for byte, at both levels, with the sanitizers clean;
- the same packed bytes with 1 thread, 8 threads and the no-threads build, and with every forced
  band count tried;
- thread sanitizer clean with 8 threads on 8 bands;
- 348 deliberately damaged packed files: each one rejected cleanly or unpacked to the right
  file, with no crash and no hang;
- 720 forced out-of-memory failures: each one reported or survived, with no crash and no wrong file;
- identical packed bytes from the NEON build on 64-bit ARM, the SSE2 build on x86-64 and the
  plain C build, and on an Android 16 (arm64) emulator, where the Java wrapper also round-tripped.

## Limits and status

- **Baseline JPEG only.** Progressive and arithmetic-coded JPEGs are stored unchanged, so they
  travel safely and gain nothing. The same goes for images above about 170 megapixels.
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
| `check_folder.sh` | try it on a folder of JPEGs |
| `tests/` | the stress tests |
| `docs/` | algorithm and file format |
| `explainer/` | interactive walk-through |
| `LICENSE` | the MIT license |

## Credits

The ideas are established ones, combined:

- block-edge prediction and band threading as in Dropbox's Lepton, after Lakhani's DCT edge prediction;
- context mixing as in the PAQ and lpaq family (Mahoney);
- adaptive multi-symbol probability tables as in AV1;
- rANS (Duda), with word-wise renormalization and interleaved states as in Giesen's ryg_rans.

Comparisons use libjxl 0.11.1 (`cjxl --lossless_jpeg=1 -e 7`).

## License

MIT. See [LICENSE](LICENSE).
