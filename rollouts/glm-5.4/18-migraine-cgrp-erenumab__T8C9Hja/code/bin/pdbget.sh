#!/bin/sh
# pdbget.sh PDBID : download mmCIF from RCSB with retries (bypasses the broken proxy)
ID=$(echo "$1" | tr a-z A-Z); H=files.rcsb.org; IP=$(python3 /app/analysis/bin/resolve.py $H)
for i in 1 2 3 4 5 6; do
  curl -s -m 120 --noproxy '*' --resolve $H:443:$IP -o /app/data/raw/pdb/$ID.cif "https://$H/download/$ID.cif"
  [ -s /app/data/raw/pdb/$ID.cif ] && grep -q "^data_$ID" /app/data/raw/pdb/$ID.cif && { echo "OK $ID $(wc -c < /app/data/raw/pdb/$ID.cif)"; exit 0; }
  sleep 2
done; echo "FAIL $ID"; exit 1
