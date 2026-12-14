#!/bin/sh
set -eu
export PATH=$HOME/miniforge3/envs/sc/bin:$PATH
IDX=/app/analysis/link1_data/gene.idx
D=/app/analysis/bulk
N=8000000; LINES=$((N*4))
while IFS='	' read -r run disease; do
  [ -z "$run" ] && continue
  mkdir -p $D/$run
  url=$(grep "^$run	" /app/analysis/bulk_runs.tsv | cut -f6 | tr ';' '\n' | head -1 | sed 's|ftp.sra.ebi.ac.uk|https://ftp.sra.ebi.ac.uk|')
  ok=0
  for attempt in 1 2 3 4 5; do
    if [ ! -f $D/$run/sub.fastq.gz ] || [ $(stat -c%s $D/$run/sub.fastq.gz) -lt 1000000 ]; then
      echo "[$run $disease] download attempt $attempt"
      curl -sL --retry 3 --retry-all-errors "$url" | pigz -dc | head -n $LINES | pigz -1 > $D/$run/sub.fastq.gz || true
    fi
    if gzip -t $D/$run/sub.fastq.gz 2>/dev/null && [ $(stat -c%s $D/$run/sub.fastq.gz) -ge 1000000 ]; then ok=1; break; fi
    python3 -c "import os; p='$D/$run/sub.fastq.gz'; os.path.exists(p) and os.remove(p)"; sleep 5
  done
  [ $ok -eq 1 ] || { echo "[$run] DOWNLOAD FAILED"; continue; }
  if [ ! -f $D/$run/abundance.tsv ] || [ $(grep -c . $D/$run/abundance.tsv) -lt 100 ]; then
    kallisto quant -i $IDX -o $D/$run --single -l 200 -s 50 -t 4 $D/$run/sub.fastq.gz > $D/$run/quant.log 2>&1
  fi
  np=$(python3 -c "import json;print(json.load(open('$D/$run/run_info.json'))['n_processed'])")
  echo "[$run] done n_processed=$np"
done << 'TAB'
ERR10211681	normal
ERR10211682	normal
ERR10211683	normal
ERR10211684	normal
ERR10211685	normal
ERR10211686	normal
ERR10211687	OA
ERR10211688	OA
ERR10211689	OA
ERR10211690	OA
ERR10211691	OA
ERR10211692	OA
TAB
echo BULK_DONE
