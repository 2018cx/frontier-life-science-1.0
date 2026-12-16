#!/bin/sh
set -eu
url="$1"
out="$2"
total="$3"
nchunks="${4:-8}"
prefix=$(wc -c < "$out")
if [ "$prefix" -gt "$total" ]; then echo "prefix exceeds total" >&2; exit 1; fi
parts="$out.parts"
mkdir -p "$parts"
remaining=$((total-prefix))
chunk=$(((remaining+nchunks-1)/nchunks))
i=0
while [ "$i" -lt "$nchunks" ]; do
  start=$((prefix+i*chunk))
  end=$((start+chunk-1))
  if [ "$end" -ge "$total" ]; then end=$((total-1)); fi
  if [ "$start" -lt "$total" ]; then
    expected=$((end-start+1))
    part="$parts/part_$(printf '%03d' "$i")"
    if [ ! -f "$part" ] || [ "$(wc -c < "$part")" -ne "$expected" ]; then
      (curl -sS -L --retry 8 --retry-delay 2 --range "$start-$end" --doh-url https://1.1.1.1/dns-query "$url" -o "$part") &
    fi
  fi
  i=$((i+1))
done
wait
for p in "$parts"/part_*; do
  cat "$p" >> "$out"
done
actual=$(wc -c < "$out")
if [ "$actual" -ne "$total" ]; then echo "size mismatch $actual $total" >&2; exit 1; fi
echo "$out $actual"
