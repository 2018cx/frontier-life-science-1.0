#!/bin/sh
set -eu
run="$1"
input="/app/analysis/raw/fastq/${run}.fastq.gz"
out="/app/analysis/results/${run}_guide_counts.tsv"
gzip -t "$input"
gzip -dc "$input" | awk '
NR%4==2 {
  total++
  if (match($0, /GTTTTAG.GCTAG|GTTTTAG..GCTAG|GNTTTAG.GCTAG|GNTTTAG..GCTAG/)) {
    start=RSTART-20
    guide=substr($0,start,20)
    if (guide !~ /N/) {count[guide]++; parsed++}
  }
}
END {
  for (guide in count) print guide "\t" count[guide]
  print "#TOTAL_READS\t" total > "/dev/stderr"
  print "#PARSED_GUIDE_READS\t" parsed > "/dev/stderr"
  print "#UNIQUE_GUIDES\t" length(count) > "/dev/stderr"
}' > "$out"
