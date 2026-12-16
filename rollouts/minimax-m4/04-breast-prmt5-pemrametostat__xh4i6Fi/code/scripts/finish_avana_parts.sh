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
  start=$((i*chunk))
  end=$((start+chunk-1))
  if [ "$end" -ge "$total" ]; then end=$((total-1)); fi
  expected=$((end-start+1))
  part="$parts/part_$(printf '%03d' "$i")"
  have=$(wc -c < "$part")
  if [ "$have" -lt "$expected" ]; then
    tail_start=$((start+have))
    tail="$part.tail"
    (curl -sS -L --retry 8 --retry-delay 2 --range "$tail_start-$end" --doh-url https://1.1.1.1/dns-query "$url" -o "$tail") &
  fi
  i=$((i+1))
done
wait
i=0
while [ "$i" -lt "$n" ]; do
  start=$((i*chunk)); end=$((start+chunk-1)); if [ "$end" -ge "$total" ]; then end=$((total-1)); fi
  expected=$((end-start+1)); part="$parts/part_$(printf '%03d' "$i")"
  if [ -f "$part.tail" ]; then
    cat "$part.tail" >> "$part"
    rm "$part.tail"
  fi
  have=$(wc -c < "$part")
  if [ "$have" -ne "$expected" ]; then echo "bad part $i $have $expected" >&2; exit 1; fi
  i=$((i+1))
done
: > "$out"
for p in "$parts"/part_[0-9][0-9][0-9]; do cat "$p" >> "$out"; done
actual=$(wc -c < "$out")
if [ "$actual" -ne "$total" ]; then echo "bad total $actual $total" >&2; exit 1; fi
echo "$out $actual"
