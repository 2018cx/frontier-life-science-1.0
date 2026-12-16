#!/bin/bash
mkdir -p /app/data/raw/magnet_GSE141910
ip=$(PYTHONPATH=/app/analysis python -c "import dnsfix;print(dnsfix._query('ftp.ncbi.nlm.nih.gov')[0])")
cut -f2 /app/analysis/magnet_selected.tsv | xargs -P 10 -I{} bash -c 'f="{}"; g=${f%%_*}; d=${g:0:7}nnn; out=/app/data/raw/magnet_GSE141910/$f; [ -s "$out" ] && exit 0; curl -sS --fail --retry 3 --connect-timeout 10 --max-time 60 --resolve ftp.ncbi.nlm.nih.gov:443:'$ip' "https://ftp.ncbi.nlm.nih.gov/geo/samples/$d/$g/suppl/$f" -o "$out" || rm -f "$out"'
