# Tests

```sh
tests/run_all.sh PHOTO_DIR [SAMPLE_DIR]
```

`PHOTO_DIR` holds a few baseline JPEG photos; three is plenty. They are only read. `SAMPLE_DIR`
is optional: a folder of unrelated `.jpg` and `.png` images that adds variety. The script exits
with 0 only if every check passed. A full run at both levels takes several minutes; the max
level under the sanitizers is the slow part.

## What you need

- a C compiler that supports the address, undefined-behaviour and thread sanitizers (clang or gcc);
- Python 3;
- `jpegtran`, `cjpeg` and `djpeg` (libjpeg-turbo) and ImageMagick's `magick`, used to build the
  test files; a variant whose tool is missing is skipped;
- optionally `cjxl` and `djxl` (libjxl) for the size comparison with JPEG XL.

## What it does

`run_all.sh` builds five binaries (release, address + undefined-behaviour sanitizers, thread
sanitizer, failing-allocation build, no-threads build) and runs two scripts at each level.

`stress.py` builds a set of test files from the photos and checks each one:

| Group | What is in it |
|---|---|
| the photos | each photo as given |
| awkward variants | EXIF and a large vendor segment added, restart markers every MCU row and every 3 MCUs, optimized Huffman tables, a second JPEG appended, 3 MB and 6 MB of data appended, grayscale, 4:2:2, 4:4:0, quality 50 and 100 |
| higher quality re-encodes | the photo decoded and saved again at quality 90, 95 (4:4:4) and 97 |
| must fall back to storing | progressive, arithmetic-coded, truncated, one byte flipped in the scan, an empty file, one byte, a bare SOI, a PNG, random data |
| tiny / odd sizes | crops of 1x1, 7x5, 8x8, 17x13, 33x9 and 250x3 pixels |
| unrelated images | everything in `SAMPLE_DIR`; PNGs are saved as JPEG at quality 75 and 92 |

For every file: pack, unpack and compare with the original; pack again with the sanitizer build
(which also unpacks its own output) and require no sanitizer report and the same packed bytes.
Then it damages packed files in six ways (a flipped bit, a changed byte, truncation, 16 random
bytes, a changed byte in the first 40, extra bytes at the end) and requires the sanitizer build
to reject each one cleanly or to produce the right file. It also prints the sizes next to
JPEG XL.

`stress2.py` reuses those files:

- the same packed bytes with 1 thread, 8 threads and the no-threads build, and exact restore
  whichever build unpacks;
- forced band counts of 2, 3, 7, 16 and 255 restore exactly;
- the thread sanitizer stays silent with 8 threads on 8 bands;
- with the failing-allocation build, each of the first 90 allocations is made to fail in turn,
  when packing and when unpacking: the run must either report "out of memory" or finish with
  the right result.

## Quick check

`./check_folder.sh DIR` (in the repository root) needs only a C compiler. It packs every JPEG in
a folder at both levels, restores it and confirms the result is identical.
