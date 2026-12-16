#!/bin/sh
set -eu
url='https://ndownloader.figshare.com/files/51064568'
out='/app/data/depmap/AvanaRawReadcounts.csv'
parts="$out.parts"
total=1038109201
n=16
chunk=$(((total+n-1)/n))
i=0
while [ "$i" -lt "$n" ]; do
  start=$((i*chunk)); end=$((start+chunk-1)); if [ "$end" -ge "$total" ]; then end=$((total-1)); fi
  expected=$((end-start+1)); part="$parts/part_$(printf '%03d' "$i")"
  have=$(wc -c < "$part")
  if [ -f "$part.tail" ]; then have=$((have+$(wc -c < "$part.tail"))); fi
  rem=$((expected-have))
  if [ "$rem" -gt 0 ]; then
    a=$((start+have)); mid=$((a+(rem-1)/2)); z=$end
    (curl -sS -L --max-time 240 --retry 3 --range "$a-$mid" --doh-url https://1.1.1.1/dns-query "$url" -o "$part.tail2a") &
    (curl -sS -L --max-time 240 --retry 3 --range "$((mid+1))-$z" --doh-url https://1.1.1.1/dns-query "$url" -o "$part.tail2b") &
  fi
  i=$((i+1))
done
wait
i=0
while [ "$i" -lt "$n" ]; do
  start=$((i*chunk)); end=$((start+chunk-1)); if [ "$end" -ge "$total" ]; then end=$((total-1)); fi
  expected=$((end-start+1)); part="$parts/part_$(printf '%03d' "$i")"
  for suffix in tail tail2a tail2b; do if [ -f "$part.$suffix" ]; then cat "$part.$suffix" >> "$part"; rm "$part.$suffix"; fi; done
  have=$(wc -c < "$part")
  if [ "$have" -ne "$expected" ]; then echo "bad part $i $have $expected" >&2; exit 1; fi
  i=$((i+1))
done
: > "$out"
for p in "$parts"/part_[0-9][0-9][0-9]; do cat "$p" >> "$out"; done
actual=$(wc -c < "$out")
if [ "$actual" -ne "$total" ]; then echo "bad total $actual $total" >&2; exit 1; fi
echo "$out $actual"
