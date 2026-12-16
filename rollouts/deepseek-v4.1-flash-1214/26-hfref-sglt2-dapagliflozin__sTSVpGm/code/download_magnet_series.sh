#!/bin/bash
ip=$(cat /tmp/ncbi_ip)
grep -m 30 'Dilated cardiomyopathy' /app/analysis/magnet_selected.tsv 2>/dev/null || true
# get 15 DCM labels from metadata via python
python - <<'PY' > /tmp/magnet_downloaded.tsv
import gzip
with gzip.open('/app/data/raw/GSE141910_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!Sample_title'): t=[x.strip('"') for x in l.rstrip().split('\t')[1:]]
  elif l.startswith('!Sample_characteristics_ch1') and 'etiology:' in l:e=[x.strip('"').replace('etiology: ','') for x in l.rstrip().split('\t')[1:]]
files=[x.rstrip().split('\t')[1] for x in open('/app/data/raw/GSE141910_filelist.txt') if x.startswith('File')]
for lab in ['Non-Failing Donor','Dilated cardiomyopathy (DCM)']:
 n=0
 for ti,ei,fi in zip(t,e,files):
  if ei==lab and n<15:print(ti+'\t'+fi);n+=1
PY
mkdir -p /app/data/raw/magnet_GSE141910
cut -f2 /tmp/magnet_downloaded.tsv | while read f; do
 gsm=${f%%_*}; d=${gsm:0:7}nnn; out=/app/data/raw/magnet_GSE141910/$f
 if [ ! -s "$out" ] || ! gzip -t "$out" 2>/dev/null; then
  curl -sS --fail --retry 5 --retry-all-errors --connect-timeout 10 --max-time 90 --resolve ftp.ncbi.nlm.nih.gov:443:$ip "https://ftp.ncbi.nlm.nih.gov/geo/samples/$d/$gsm/suppl/$f" -o "$out" || rm -f "$out"
 fi
done
