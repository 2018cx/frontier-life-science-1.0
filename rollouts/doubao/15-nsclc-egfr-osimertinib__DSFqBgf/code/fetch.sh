#!/bin/sh
# retry wrapper: fetch_url url outfile
url="$1"; out="$2"; n=0
while [ $n -lt 5 ]; do
  if curl -fsSL --retry 2 --max-time 120 -A "Mozilla/5.0 (research; contact via local env)" -o "$out" "$url"; then
    echo "OK $url -> $out ($(wc -c < "$out") bytes)"; exit 0
  fi
  n=$((n+1)); sleep $((n*3))
done
echo "FAIL $url"; exit 1
