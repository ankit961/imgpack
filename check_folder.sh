#!/bin/bash
# Repack every JPEG in a folder with imgpack at both levels, restore it, and confirm the restored file is identical.
# Shows the sizes next to JPEG XL when cjxl is installed. Your photos are only read, never changed.
# usage: ./check_folder.sh /path/to/photos
set -u
dir="${1:?usage: check_folder.sh FOLDER}"
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cc -O2 -o "$tmp/imgpack" "$here/imgpack.c" "$here/imgpack_cli.c" -lpthread || exit 1
size() { wc -c < "$1" | tr -d ' '; }
printf "%-30s %9s %11s %12s %11s  %s\n" file "JPEG KB" "JPEG XL KB" "imgpack fast" "imgpack max" restored
tj=0; tx=0; tf=0; tm=0; tfx=0; tmx=0; bad=0; n=0
shopt -s nullglob nocaseglob
for f in "$dir"/*.jpg "$dir"/*.jpeg; do
  ok=identical
  for lv in 1 2; do
    "$tmp/imgpack" c "$f" "$tmp/a$lv.imp" -l $lv && "$tmp/imgpack" d "$tmp/a$lv.imp" "$tmp/a.jpg" && cmp -s "$f" "$tmp/a.jpg" || ok=DIFFERENT
  done
  [ "$ok" = identical ] || bad=$((bad+1))
  j=$(size "$f"); l1=$(size "$tmp/a1.imp"); l2=$(size "$tmp/a2.imp"); x=0
  if command -v cjxl >/dev/null && cp "$f" "$tmp/x.jpg" && cjxl --quiet --lossless_jpeg=1 "$tmp/x.jpg" "$tmp/x.jxl" 2>/dev/null; then x=$(size "$tmp/x.jxl"); tx=$((tx+x)); tfx=$((tfx+l1)); tmx=$((tmx+l2)); fi
  printf "%-30s %9d %11s %12d %11d  %s\n" "$(basename "$f" | cut -c1-30)" $((j/1000)) "$([ "$x" -gt 0 ] && echo $((x/1000)) || echo -)" $((l1/1000)) $((l2/1000)) "$ok"
  tj=$((tj+j)); tf=$((tf+l1)); tm=$((tm+l2)); n=$((n+1))
done
[ "$n" -eq 0 ] && { echo "no .jpg files in $dir"; exit 1; }
printf "%-30s %9d %11s %12d %11d  %s\n" "TOTAL ($n files)" $((tj/1000)) "$([ "$tx" -gt 0 ] && echo $((tx/1000)) || echo -)" $((tf/1000)) $((tm/1000)) "$([ "$bad" -eq 0 ] && echo "all identical" || echo "$bad DIFFERENT")"
awk -v j="$tj" -v f="$tf" -v m="$tm" -v x="$tx" -v fx="$tfx" -v mx="$tmx" 'BEGIN {
  printf "fast: %.1f%% smaller than the JPEGs", 100*(1-f/j); if (x > 0) printf ", %.1f%% smaller than JPEG XL", 100*(1-fx/x); print ""
  printf "max:  %.1f%% smaller than the JPEGs", 100*(1-m/j); if (x > 0) printf ", %.1f%% smaller than JPEG XL", 100*(1-mx/x); print "" }'
[ "$bad" -eq 0 ]
