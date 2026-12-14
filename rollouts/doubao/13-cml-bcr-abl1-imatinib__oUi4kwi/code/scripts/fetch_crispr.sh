#!/bin/bash
cd /app/analysis/data/depmap
OUT=CRISPR_subset_v2.csv
for attempt in 1 2 3 4 5 6; do
  echo "attempt $attempt $(date)" >> stream2.log
  curl -sL --retry 3 --retry-all-errors --connect-timeout 30 -m 2400 \
    "https://ndownloader.figshare.com/files/46489063" | python3 -c "
import sys,csv
want={'ABL1','BCR','KIT','PDGFRA','PDGFRB','SRC','EGFR','BRAF','MYC','RPL8','RPS6','POLR2A','HPRT1'}
r=csv.reader(sys.stdin)
hdr=next(r)
w=csv.writer(open('$OUT','w'))
w.writerow(hdr); n=0
for row in r:
    g=row[0].split(' (')[0]
    if g in want:
        w.writerow(row); n+=1
print('rows kept',n,file=sys.stderr)
" >> stream2.log 2>&1
  if grep -q "rows kept 1[0-9]" stream2.log; then echo "SUCCESS" >> stream2.log; break; fi
  sleep 5
done
