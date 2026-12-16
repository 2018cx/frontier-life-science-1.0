#!/bin/sh
# resumable direct download (bypasses the broken proxy); loops until curl reports completion
URL="$1"; OUT="$2"; shift 2
HOST=$(echo "$URL" | sed -E 's#^[a-z]+://([^/:]+).*#\1#')
IP=$(python3 /app/analysis/bin/resolve.py "$HOST")
for i in $(seq 1 200); do
  curl -s -m 3600 --noproxy '*' --resolve "$HOST:443:$IP" -C - -o "$OUT" -A "Mozilla/5.0 (research script)" "$URL"; rc=$?
  sz=$(wc -c < "$OUT")
  # rc 0 or 33 (range not satisfiable => already complete) both mean done; retry on other codes
  [ $rc -eq 0 ] || [ $rc -eq 33 ] && { echo "DONE rc=$rc bytes=$sz $URL"; exit 0; }
  sleep 5
done; exit 1
