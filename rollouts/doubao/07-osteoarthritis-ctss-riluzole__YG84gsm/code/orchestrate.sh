#!/bin/sh
set -e
while IFS='	' read -r label run r1 r2; do
  [ -z "$label" ] && continue
  /app/analysis/download_sample.sh "$label" "$run" "$r1" "$r2" 12000000
  LABEL=$label /app/analysis/process_sample.sh
done < /app/analysis/samples.tsv
echo ALL_DONE
