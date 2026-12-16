#!/usr/bin/env python3
import json,re,gzip,os
from collections import Counter
import pandas as pd
from Bio.Seq import Seq
rows=json.load(open('ena/metadata/PRJNA573567_read_runs.json'))
comp=str.maketrans('ACGTN','TGCAN')
def rc(s):return s.translate(comp)[::-1]
contexts=[('GCAGCA','TGCACT'),('GCAGCA','TGCACAC'),('GCCGCA','TGCACT'),('GCCGCA','TGCACAC')]
d={}
for L,R in contexts:
 for i in range(64):
  cod=''.join('ACGT'[(i//(4**k))%4] for k in (2,1,0));aa=str(Seq(cod).translate());p=L+cod+R
  d.setdefault(p,set()).add(aa);d.setdefault(rc(p),set()).add(aa)
out=[]
for r in rows:
 m=re.match(r'^(.*?)-(\d+)$',r['sample_alias'])
 if not m or 'H3N2' not in r['experiment_title']:continue
 path=f"ena/PRJNA573567/fastq_r1/{r['run_accession']}_1.fastq.gz"
 if not os.path.exists(path):continue
 counts=Counter();total=0;amb=0
 with gzip.open(path,'rt') as f:
  for n,line in enumerate(f):
   if n%4!=1:continue
   s=line.strip().upper();total+=1;hits=set()
   for i in range(len(s)-14):
    aa=d.get(s[i:i+15])
    if aa:hits|=aa
   if len(hits)==1:counts[next(iter(hits))]+=1
   elif len(hits)>1:amb+=1
 pos=sum(counts.values())
 out.append(dict(run=r['run_accession'],patient=m.group(1),timepoint=int(m.group(2)),subtype='PA_H3N2',total_reads=total,probe_positive=pos,ambiguous_probe_reads=amb,I_count=counts['I'],I_fraction=counts['I']/pos if pos else None,alt_calls=';'.join(f'{k}:{v}' for k,v in sorted(counts.items()) if k!='I'),alt_fraction=';'.join(f'{k}:{v/pos:.5f}' for k,v in sorted(counts.items()) if k!='I' and pos)))
x=pd.DataFrame(out).sort_values(['patient','timepoint']);x.to_csv('ena/PRJNA573567/i38_screen_H3N2.tsv',sep='\t',index=False)
print('runs',len(x),'probe-positive',x.probe_positive.sum(),'median',x.probe_positive.median())
print(x[x.probe_positive>0][['run','patient','timepoint','probe_positive','I_fraction','alt_calls','alt_fraction']].to_string(index=False))
