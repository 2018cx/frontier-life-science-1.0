#!/usr/bin/env python3
import pandas as pd, glob, os, re
files=glob.glob('analysis/raw/GCST900*_gene_burden.tsv.gz')
rows=[]
for p in files:
 d=pd.read_csv(p,sep='\t',low_memory=False)
 mask=d.astype(str).apply(lambda c:c.str.contains(r'ADRB2|ENSG00000169252',case=False,regex=True)).any(axis=1)
 x=d[mask].copy();x.insert(0,'file',os.path.basename(p));rows.append(x)
 print('\nFILE',os.path.basename(p),'rows',len(d),'ADRB2 rows',len(x))
 if len(x): print(x.to_string(index=False))
out=pd.concat(rows,ignore_index=True) if rows else pd.DataFrame();out.to_csv('analysis/results/ADRB2_gene_burden_rows.csv',index=False)
