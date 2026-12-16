#!/bin/sh
# Tin et al. 2019 trans-ancestral serum urate (GRCh37, space-delimited)
SRC=/app/data/raw/tin2019_urate_all741.txt.gz
T=/app/analysis/tables
gzip -dc "$SRC" | awk -v R=$T/tin2019_urate_XDH_region_hg19.tsv -v S=$T/tin2019_urate_gwsig_p5e-8.tsv -v S2=$T/tin2019_urate_p1e-6.tsv '
NR==1{h=$0; print h > R; print h > S; print h > S2; next}
{ if ($1=="2" && $2+0>=31400000 && $2+0<=31700000) print > R;
  p=$9+0;
  if (p < 5e-8) print > S;
  if (p < 1e-6) print > S2;
  n++ }
END{ printf "total_variants=%d\n", n > "/app/analysis/logs/05_tin_counts.txt" }
'
wc -l $T/tin2019_urate_XDH_region_hg19.tsv $T/tin2019_urate_gwsig_p5e-8.tsv $T/tin2019_urate_p1e-6.tsv >> /app/analysis/logs/05_tin_counts.txt
