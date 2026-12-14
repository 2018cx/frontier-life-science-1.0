#!/bin/sh
# usage: run_sample.sh <run_acc> <label> <r1_url> <r2_url> [n_pairs]
set -e
RUN=$1; LABEL=$2; R1=$3; R2=$4; N=${5:-12000000}
LINES=$((N*4))
D=/app/analysis/link1_data/$LABEL
mkdir -p $D
export PATH=$HOME/miniforge3/envs/sc/bin:$PATH
IDX=/app/analysis/link1_data/gene.idx
T2G=/app/analysis/link1_data/t2g_gene.tsv
cd $D
if [ ! -f sub_R1.fastq.gz ]; then
  echo "[$LABEL] downloading first $N pairs from $RUN ..."
  curl -sL --retry 3 "$R1" | zcat 2>/dev/null | head -n $LINES | gzip -1 > sub_R1.fastq.gz
  curl -sL --retry 3 "$R2" | zcat 2>/dev/null | head -n $LINES | gzip -1 > sub_R2.fastq.gz
fi
ls -la sub_R1.fastq.gz sub_R2.fastq.gz
echo "[$LABEL] kallisto bus"
kallisto bus -i $IDX -o bus -x 10xv3 -t 8 -g $T2G sub_R1.fastq.gz sub_R2.fastq.gz > bus.log 2>&1
echo "[$LABEL] bustools pipeline"
cd bus
bustools correct -w 10xv3_whitelist.txt -p output.correct > correct.log 2>&1
bustools sort -t 8 -m 4G -o output.correct.sort.bus output.correct > sort.log 2>&1
bustools count --genecounts -g transcripts-to-genes.txt -o genecounts -e matrix.ec -t transcripts.txt output.correct.sort.bus > count.log 2>&1
echo "[$LABEL] DONE"
ls -la genecounts/
