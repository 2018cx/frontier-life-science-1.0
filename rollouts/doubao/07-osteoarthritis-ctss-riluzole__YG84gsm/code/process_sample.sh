#!/bin/sh
# usage: process_sample.sh <label>
set -e
export PATH=$HOME/miniforge3/envs/sc/bin:$PATH
D=/app/analysis/link1_data/$LABEL
IDX=/app/analysis/link1_data/gene.idx
WL=/app/analysis/link1_data/10xv3_whitelist.txt
cd $D
if [ ! -f bus/output.bus ]; then
  kallisto bus -i $IDX -o bus -x 10xv3 -t 8 sub_R1.fastq.gz sub_R2.fastq.gz > bus_kallisto.log 2>&1
fi
cd bus
cp -n $WL 10xv3_whitelist.txt
if [ ! -f genemap.tsv ]; then
python3 - << 'PY'
with open('transcripts.txt') as f, open('genemap.tsv','w') as o:
    for line in f:
        h=line.strip(); o.write(h+'\t'+h.split('|')[1]+'\n')
PY
fi
[ -f output.correct.bus ] || bustools correct -w 10xv3_whitelist.txt -o output.correct.bus output.bus > correct.log 2>&1
[ -f output.correct.sort.bus ] || bustools sort -t 8 -m 4G -T tmp_ -o output.correct.sort.bus output.correct.bus > sort.log 2>&1
[ -f genecounts.mtx ] || bustools count --genecounts -g genemap.tsv -e matrix.ec -t transcripts.txt -o genecounts output.correct.sort.bus > count.log 2>&1
echo "[$LABEL] matrix done: $(wc -l < genecounts.barcodes.txt) barcodes x $(wc -l < genecounts.genes.txt) genes"
