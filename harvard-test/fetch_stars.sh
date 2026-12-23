#!/usr/bin/env bash
# ATLAS-REFCAT2 to magnitude 16 (Tonry et al. 2018), 6.3 GB, in parts so that it can resume. Run again until it says "complete".
set -u
cd "$(dirname "$0")/data" && mkdir -p refcat && cd refcat
export URL=https://archive.stsci.edu/hlsps/atlas-refcat2/orig/hlsp_atlas-refcat2_atlas_ccd_00-m-16_multi_v1_cat.tbz
export SIZE=6336628185 STEP=100000000
part() {
  a=$(( $1*STEP )); b=$(( a+STEP-1 )); [ $b -ge $SIZE ] && b=$(( SIZE-1 ))
  f=$(printf 'part-%03d' "$1"); want=$(( b-a+1 ))
  [ "$(stat -c %s "$f" 2>/dev/null)" = "$want" ] && return
  for k in 1 2 3 4 5; do
    curl -sSL --max-time 3600 -r $a-$b -o "$f.tmp" "$URL" && [ "$(stat -c %s "$f.tmp")" = "$want" ] && mv "$f.tmp" "$f" && echo "$(date +%H:%M) $f" && return
    sleep $(( 20*k ))
  done
  echo "$f failed"
}
export -f part
last=$(( (SIZE-1)/STEP ))
seq 0 $last | xargs -P 4 -I{} bash -c 'part {}'
[ "$(cat part-??? | wc -c)" = "$SIZE" ] && cat part-??? > refcat2-00-16.tbz && rm part-??? && echo complete
