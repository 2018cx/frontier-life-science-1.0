#!/bin/sh
# usage: download_sample.sh <label> <run_acc> <r1_url> <r2_url> [n_pairs]
set -e
LABEL=$1; RUN=$2; R1=$3; R2=$4; N=${5:-12000000}; LINES=$((N*4))
D=/app/analysis/link1_data/$LABEL
mkdir -p $D; cd $D
export PATH=$HOME/miniforge3/envs/sc/bin:$PATH
fetch() {
  url=$1; out=$2
  ok=0
  for attempt in 1 2 3 4 5 6; do
    if [ ! -f "$out" ] || [ $(stat -c%s "$out") -lt 1000000 ]; then
      echo "[$LABEL] $out attempt $attempt"
      curl -sL --retry 3 --retry-all-errors "$url" | pigz -dc | head -n $LINES | pigz -1 > "$out" || true
    fi
    if gzip -t "$out" 2>/dev/null && [ $(stat -c%s "$out") -ge 1000000 ]; then ok=1; break; fi
    python3 -c "import os;p='$out';os.path.exists(p) and os.remove(p)"; sleep 5
  done
  [ $ok -eq 1 ] || { echo "[$LABEL] FAILED $out"; exit 1; }
}
fetch "$R1" sub_R1.fastq.gz
fetch "$R2" sub_R2.fastq.gz
echo "[$LABEL] downloaded $(zcat sub_R1.fastq.gz | wc -l) R1 lines, $(zcat sub_R2.fastq.gz | wc -l) R2 lines"
