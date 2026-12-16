#!/usr/bin/env python3
import gzip,sys,re,pandas as pd
for fn in sys.argv[1:]:
 rows={}; n=None
 with gzip.open(fn,'rt',errors='replace') as fh:
  for line in fh:
   if not line.startswith('!Sample_'): continue
   parts=line.rstrip('\n').split('\t'); key=parts[0][8:]; vals=[x.strip('"') for x in parts[1:]]
   n=len(vals)
   if key in rows:
    i=2
    while f'{key}_{i}' in rows: i+=1
    key=f'{key}_{i}'
   rows[key]=vals
 d=pd.DataFrame(rows)
 d['sample_key']=d['title'].str.extract(r'^(\d+)')[0]
 d.to_csv(fn.replace('.txt.gz','_samples.tsv'),sep='\t',index=False)
 print(fn,d.shape,d.columns.tolist())
 print(d[['geo_accession','sample_key','title']].head().to_string(index=False))
