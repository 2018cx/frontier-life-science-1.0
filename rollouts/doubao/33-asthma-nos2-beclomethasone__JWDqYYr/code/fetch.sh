#!/bin/sh
url="$1"; out="$2"; n=0
while [ $n -lt 8 ]; do
  if curl -sSL --compressed --max-time 590 -o "$out.tmp" "$url"; then mv "$out.tmp" "$out"; echo "OK $out ($(wc -c < "$out") bytes)"; exit 0; fi
  n=$((n+1)); sleep $((n*2))
done
echo "FAIL $url"; exit 1
