#!/bin/bash
# Repack every JPEG and PNG in a folder with imgpack at both levels, restore it, and confirm the restored file is identical.
# Shows the JPEG sizes next to JPEG XL when cjxl is installed. Your files are only read, never changed.
# usage: ./check_folder.sh /path/to/photos
set -u
dir="${1:?usage: check_folder.sh FOLDER}"
here="$(cd "$(dirname "$0")" && pwd)"
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
cc -O2 -o "$tmp/imgpack" "$here/imgpack.c" "$here/imgpack_cli.c" -lpthread || exit 1
size() { wc -c < "$1" | tr -d ' '; }
printf "%-30s %9s %11s %12s %11s  %s\n" file "file KB" "JPEG XL KB" "imgpack fast" "imgpack max" restored
tj=0; tx=0; tf=0; tm=0; tfx=0; tmx=0; pj=0; pf=0; pm=0; bad=0; n=0
shopt -s nullglob nocaseglob
for f in "$dir"/*.jpg "$dir"/*.jpeg "$dir"/*.png; do
  ok=identical
  for lv in 1 2; do
    "$tmp/imgpack" c "$f" "$tmp/a$lv.imp" -l $lv && "$tmp/imgpack" d "$tmp/a$lv.imp" "$tmp/a.out" && cmp -s "$f" "$tmp/a.out" || ok=DIFFERENT
  done
  [ "$ok" = identical ] || bad=$((bad+1))
  j=$(size "$f"); l1=$(size "$tmp/a1.imp"); l2=$(size "$tmp/a2.imp"); x=0
  case "$f" in
    *.[pP][nN][gG]) pj=$((pj+j)); pf=$((pf+l1)); pm=$((pm+l2)) ;;
    *) tj=$((tj+j)); tf=$((tf+l1)); tm=$((tm+l2))
       if command -v cjxl >/dev/null && cp "$f" "$tmp/x.jpg" && cjxl --quiet --lossless_jpeg=1 "$tmp/x.jpg" "$tmp/x.jxl" 2>/dev/null; then x=$(size "$tmp/x.jxl"); tx=$((tx+x)); tfx=$((tfx+l1)); tmx=$((tmx+l2)); fi ;;
  esac
  printf "%-30s %9d %11s %12d %11d  %s\n" "$(basename "$f" | cut -c1-30)" $((j/1000)) "$([ "$x" -gt 0 ] && echo $((x/1000)) || echo -)" $((l1/1000)) $((l2/1000)) "$ok"
  n=$((n+1))
done
[ "$n" -eq 0 ] && { echo "no .jpg or .png files in $dir"; exit 1; }
printf "%-30s %9d %11s %12d %11d  %s\n" "TOTAL ($n files)" $(((tj+pj)/1000)) "$([ "$tx" -gt 0 ] && echo $((tx/1000)) || echo -)" $(((tf+pf)/1000)) $(((tm+pm)/1000)) "$([ "$bad" -eq 0 ] && echo "all identical" || echo "$bad DIFFERENT")"
awk -v j="$tj" -v f="$tf" -v m="$tm" -v x="$tx" -v fx="$tfx" -v mx="$tmx" -v pj="$pj" -v pf="$pf" -v pm="$pm" 'BEGIN {
  if (j > 0) {
    printf "JPEG, fast: %.1f%% smaller than the JPEGs", 100*(1-f/j); if (x > 0) printf ", %.1f%% smaller than JPEG XL", 100*(1-fx/x); print ""
    printf "JPEG, max:  %.1f%% smaller than the JPEGs", 100*(1-m/j); if (x > 0) printf ", %.1f%% smaller than JPEG XL", 100*(1-mx/x); print "" }
  if (pj > 0) printf "PNG:        %.1f%% smaller than the PNGs (fast), %.1f%% (max)\n", 100*(1-pf/pj), 100*(1-pm/pj) }'
[ "$bad" -eq 0 ]
