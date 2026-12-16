#!/bin/sh
# dfetch.sh URL OUT [curl args...]  -- direct download bypassing the broken proxy
URL="$1"; OUT="$2"; shift 2
HOST=$(echo "$URL" | sed -E 's#^[a-z]+://([^/:]+).*#\1#')
IP=$(python3 /app/analysis/bin/resolve.py "$HOST") || exit 1
for i in 1 2 3 4; do
  curl -sL -m 900 --noproxy '*' --resolve "$HOST:443:$IP" -A "Mozilla/5.0 (research script)" -o "$OUT" -w "HTTP %{http_code} %{size_download} bytes %{time_total}s $URL\n" "$@" "$URL" && [ -s "$OUT" ] && exit 0
  sleep 5
done
exit 1
