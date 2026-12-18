#!/bin/sh
set -eu
base=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics
curl -LfS --retry 6 --retry-delay 2 -C - "$base/GCST90000001-GCST90001000/GCST90000016/harmonised/GCST90000016.h.tsv.gz" -o /app/data/raw/GCST90000016.h.tsv.gz > /app/analysis/logs/GCST90000016_download.log 2>&1 &
curl -LfS --retry 6 --retry-delay 2 -C - "$base/GCST90129001-GCST90130000/GCST90129450/harmonised/GCST90129450.h.tsv.gz" -o /app/data/raw/GCST90129450.h.tsv.gz > /app/analysis/logs/GCST90129450_download.log 2>&1 &
curl -LfS --retry 6 --retry-delay 2 -C - "$base/GCST90475001-GCST90476000/GCST90475837/harmonised/GCST90475837.h.tsv.gz" -o /app/data/raw/GCST90475837.h.tsv.gz > /app/analysis/logs/GCST90475837_download.log 2>&1 &
wait
echo all_downloads_complete
