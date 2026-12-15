#!/bin/sh
# resilient_fetch URL OUTFILE [max_tries]
url="$1"; out="$2"; tries="${3:-20}"
i=0
while [ "$i" -lt "$tries" ]; do
  i=$((i+1))
  code=$(curl -L -sS -m 1200 --retry 2 --retry-all-errors --retry-delay 5 -w '%{http_code}' -o "$out.tmp" "$url" 2>/tmp/fetch_err)
  sz=$(stat -c%s "$out.tmp" 2>/dev/null || echo 0)
  if [ "$code" = "200" ] && [ "$sz" -gt 1000 ]; then mv "$out.tmp" "$out"; echo "OK $out $sz (try $i)"; exit 0; fi
  echo "try $i failed code=$code size=$sz: $(tail -1 /tmp/fetch_err)"
  sleep 8
done
echo "GIVEUP $url"; exit 1
