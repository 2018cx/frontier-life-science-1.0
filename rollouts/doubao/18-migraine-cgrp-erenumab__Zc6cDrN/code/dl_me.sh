#!/bin/sh
while true; do
  if gzip -t /app/data/raw/GCST90000016.h.tsv.gz 2>/dev/null; then echo ME_DONE; break; fi
  curl -sS --http1.1 --retry 6 --retry-all-errors -C - -m 2400 -o /app/data/raw/GCST90000016.h.tsv.gz "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz" || true
  sleep 2
done
ls -la /app/data/raw/GCST90000016.h.tsv.gz
