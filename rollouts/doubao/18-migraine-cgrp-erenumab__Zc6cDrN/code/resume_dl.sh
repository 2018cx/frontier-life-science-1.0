#!/bin/sh
url="$1"; out="$2"; expect="$3"
for i in $(seq 1 200); do
  cur=$(stat -c %s "$out" 2>/dev/null || echo 0)
  if [ "$expect" -gt 0 ] && [ "$cur" -ge "$expect" ]; then echo "DONE $out $cur"; break; fi
  curl -sS --http1.1 --retry 5 --retry-all-errors -C - -m 1800 -o "$out" "$url" || true
  sleep 2
done
