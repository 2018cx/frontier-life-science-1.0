#!/bin/sh
set -eu
input="$1"
out="$2"
candidates="/app/analysis/raw/genome/brunello_panel_candidates.tsv"
gzip -dc "$input" | awk -F '\t' '
NR==FNR { if (FNR>1) gene[$2]=$1; next }
FNR%4==2 {
  total++
  if (match($0, /CTTGTGGAAAGGACGAAACACCG/)) {
    parsed++
    q=RSTART+23
    g1=substr($0,q,20)
    g2="G" substr($0,q,19)
    if (length(g1)==20 && g1 !~ /N/ && g1 in gene) count[gene[g1] SUBSEP g1]++
    if (length(g2)==20 && g2 !~ /N/ && g2 != g1 && g2 in gene) count[gene[g2] SUBSEP g2]++
  }
}
END {
  for (key in count) {
    split(key,parts,SUBSEP)
    print parts[1] "\t" parts[2] "\t" count[key]
  }
  print "#TOTAL_READS\t" total > "/dev/stderr"
  print "#PARSED_GUIDE_READS\t" parsed > "/dev/stderr"
  print "#PANEL_GUIDES_DETECTED\t" length(count) > "/dev/stderr"
}' "$candidates" - > "$out"
