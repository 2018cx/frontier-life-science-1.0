#!/bin/sh
SIZE=40325876040
CHUNK=200000000
i=0; start=0
: > /tmp/chunks.txt
while [ $start -lt $SIZE ]; do
  end=$((start+CHUNK+4095)); [ $end -ge $SIZE ] && end=$((SIZE-1))
  echo "$i $start $end" >> /tmp/chunks.txt
  start=$((start+CHUNK+1)); i=$((i+1))
done
wc -l /tmp/chunks.txt
cat /tmp/chunks.txt | xargs -P 16 -n 3 /app/analysis/scripts/pc_worker.sh
echo SCAN_DONE
