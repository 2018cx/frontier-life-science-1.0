#!/bin/sh
SRC=/app/data/raw/tin2019_gout_all201.txt.gz
T=/app/analysis/tables
gzip -dc "$SRC" | awk -v R=$T/tin2019_gout_XDH_region_hg19.tsv -v S=$T/tin2019_gout_gwsig_p5e-8.tsv '
NR==1{h=$0; print h > R; print h > S; next}
{ if ($1=="2" && $2+0>=31400000 && $2+0<=31700000) print > R;
  p=$9+0;
  if (p < 5e-8) print > S;
  n++ }
END{ printf "total_variants=%d\n", n > "/app/analysis/logs/05b_gout_counts.txt" }
'
wc -l $T/tin2019_gout_XDH_region_hg19.tsv $T/tin2019_gout_gwsig_p5e-8.tsv >> /app/analysis/logs/05b_gout_counts.txt
