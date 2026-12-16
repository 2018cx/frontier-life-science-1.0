#!/bin/sh
# Extract chr12 CACNA1C +/-1 Mb (GRCh37) from the three Evangelou files.
set -eu
cd /app/analysis/data
for trait in SBP DBP PP; do
  gzip -cd "Evangelou_30224653_${trait}.txt.gz" | awk -v trait="$trait" '
    NR==1 { if ($1=="MarkerName") print "MarkerName\tAllele1\tAllele2\tFreq1\tEffect\tStdErr\tP\tTotalSampleSize\tN_effective"; next }
    { split($1,a,":"); if (a[1]=="12" && a[2]>=1079952 && a[2]<=3802108) print }
  ' > "/app/analysis/data/gwas_CACNA1C_${trait}_hg19.tsv"
done
