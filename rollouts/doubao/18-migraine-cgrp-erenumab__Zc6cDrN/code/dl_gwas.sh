#!/bin/sh
set -x
# FinnGen R12 G6_MIGRAINE
while true; do
  cur=$(stat -c %s /app/data/raw/finngen_R12_G6_MIGRAINE.gz 2>/dev/null || echo 0)
  [ "$cur" -ge 816941370 ] && break
  curl -sS --http1.1 --retry 6 --retry-all-errors -C - -m 2400 -o /app/data/raw/finngen_R12_G6_MIGRAINE.gz "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_G6_MIGRAINE.gz" || true
  sleep 2
done
echo FINNGEN_DONE
# UKB harmonised (unknown total; loop until server says complete and gzip valid)
while true; do
  if gzip -t /app/data/raw/GCST90671940.h.tsv.gz 2>/dev/null; then break; fi
  curl -sS --http1.1 --retry 6 --retry-all-errors -C - -m 2400 -o /app/data/raw/GCST90671940.h.tsv.gz "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90671001-GCST90672000/GCST90671940/harmonised/GCST90671940.h.tsv.gz" || true
  sleep 2
done
echo UKB_DONE
ls -la /app/data/raw/
