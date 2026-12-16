#!/bin/sh
T=/app/analysis/tables
# Tin 2019 gout effects at the urate instruments
gzip -dc /app/data/raw/tin2019_gout_all201.txt.gz | awk -v L=$T/mr_instrument_rsids.txt 'BEGIN{while((getline l < L)>0) want[l]=1} NR>1 && ($3 in want) {print}' > $T/outcome_tin_gout_at_instruments.tsv
# FinnGen R9 M13_GOUT effects at the urate instruments
gzip -dc /app/data/raw/finngen_R9_M13_GOUT.gz | awk -v L=$T/mr_instrument_rsids.txt 'BEGIN{while((getline l < L)>0) want[l]=1} NR>1 { n=split($5,a,/[,;]/); for(i=1;i<=n;i++) if(a[i] in want){print; break} }' > $T/outcome_finngen_gout_at_instruments.tsv
wc -l $T/outcome_tin_gout_at_instruments.tsv $T/outcome_finngen_gout_at_instruments.tsv
