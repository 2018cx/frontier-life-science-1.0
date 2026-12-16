#!/bin/sh
cd /app/data/raw/depmap
while read n s u; do
  [ -s "$n" ] && continue
  curl -sS -L --retry 3 -o "$n.part" "$u" && mv "$n.part" "$n" && echo "$n ok $(date +%T)"
done < urls.txt
echo DEPMAPDONE
