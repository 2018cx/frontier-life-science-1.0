#!/bin/bash
set -u
mkdir -p /app/data/raw/magnet_GSE141910
awk -F '\t' '$1=="File" && $2 ~ /\.csv.gz$/ {print $2}' /app/data/raw/GSE141910_filelist.txt | while read f; do
 gsm=${f%%_*}
 ip=$(PYTHONPATH=/app/analysis python -c "import dnsfix;print(dnsfix._query('ftp.ncbi.nlm.nih.gov')[0])")
 out=/app/data/raw/magnet_GSE141910/$f
 if [ ! -s "$out" ]; then
  curl -sS --fail --retry 2 --connect-timeout 10 --max-time 30 --resolve ftp.ncbi.nlm.nih.gov:443:$ip "https://ftp.ncbi.nlm.nih.gov/geo/samples/${gsm:0:5}nnn/$gsm/suppl/$f" -o "$out" || rm -f "$out"
 fi
 if [ $(( $(ls /app/data/raw/magnet_GSE141910 | wc -l) % 25 )) -eq 0 ]; then echo "DONE $(ls /app/data/raw/magnet_GSE141910 | wc -l)"; fi
done
