#!/bin/sh
set -eu
curl -L --fail --retry 2 --max-time 700 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE145nnn/GSE145926/suppl/GSE145926_RAW.tar' -o /app/data/raw/GSE145926_RAW.tar
tar -tf /app/data/raw/GSE145926_RAW.tar > /app/data/raw/GSE145926_RAW.filelist.txt
cat /app/data/raw/GSE145926_RAW.filelist.txt
