#!/bin/sh
url="$1"; out="$2"
for i in 1 2 3 4 5 6 7 8; do
  curl -fS --retry 3 --retry-all-errors -sS --max-time 400 -o "$out" "$url" && echo "OK $out ($(stat -c%s "$out") bytes)" && exit 0
  echo "attempt $i failed for $out, retrying..."; sleep 3
done
echo "FAILED $url"; exit 1
