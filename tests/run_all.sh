#!/bin/bash
# Builds the six test binaries and runs the whole suite, JPEG and PNG, at both levels.
# usage: tests/run_all.sh PHOTO_DIR [SAMPLE_DIR]
#   PHOTO_DIR   a few baseline JPEG photos (they are only read)
#   SAMPLE_DIR  optional folder of unrelated .jpg / .png images
# Needs a C compiler with the address, undefined-behaviour and thread sanitizers (clang or gcc),
# python3, jpegtran / cjpeg / djpeg and ImageMagick; cjxl / djxl, sips, Pillow and OpenCV are optional.
# See tests/README.md.
set -u
photos="${1:?usage: tests/run_all.sh PHOTO_DIR [SAMPLE_DIR]}"; samples="${2:-}"
here="$(cd "$(dirname "$0")" && pwd)"; root="$(dirname "$here")"
out="$(mktemp -d)"; trap 'rm -rf "$out"' EXIT
src="$root/imgpack.c $root/imgpack_cli.c"
cc -O2 -o "$out/imgpack" $src -lpthread &&
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -o "$out/imgpack_san" $src -lpthread &&
cc -O1 -g -fsanitize=thread -o "$out/imgpack_tsan" $src -lpthread &&
cc -O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer -DIMGPACK_TEST_ALLOC -o "$out/imgpack_af" $src -lpthread &&
cc -O2 -DIMGPACK_NO_THREADS -o "$out/imgpack_nothr" $src &&
cc -O2 -DIMGPACK_STATS -o "$out/imgpack_stats" $src -lpthread -lm || { echo "build failed"; exit 2; }
rc=0
for lv in 1 2; do
  echo "================ level $lv ($([ $lv = 1 ] && echo fast || echo max)) ================"
  export IMGPACK_LEVEL=$lv
  python3 "$here/stress.py" "$photos" "$out/work$lv" "$out/imgpack" "$out/imgpack_san" $samples || rc=1
  python3 "$here/stress2.py" "$out/work$lv" "$out/imgpack" "$out/imgpack_tsan" "$out/imgpack_af" "$out/imgpack_nothr" || rc=1
  echo "---------------- PNG, level $lv ----------------"
  python3 "$here/stress_png.py" "$photos" "$out/png$lv" "$out/imgpack" "$out/imgpack_san" "$out/imgpack_stats" $samples || rc=1
  python3 "$here/stress2.py" "$out/png$lv" "$out/imgpack" "$out/imgpack_tsan" "$out/imgpack_af" "$out/imgpack_nothr" || rc=1
done
[ $rc = 0 ] && echo "ALL TESTS PASSED" || echo "SOME TESTS FAILED"
exit $rc
