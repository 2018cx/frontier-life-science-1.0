#!/usr/bin/env python3
import json,re,gzip,os
from collections import Counter,defaultdict
from Bio.Seq import Seq
rows=json.load(open('ena/metadata/PRJNA573567_read_runs.json'))
flanks={'PA_H1N1pdm':('GCTGCA','TGCACACA'),'PA_H3N2':('GCCGCA','TGCACACA')}
comp=str.maketrans('ACGTN','TGCAN')
def rc(s):return s.translate(comp)[::-1]
probes={}
for sub,(L,R) in flanks.items():
 d={}
 for i in range(64):
  cod=''.join('ACGT'[(i//(4**k))%4] for k in (2,1,0));aa=str(Seq(cod).translate());p=L+cod+R
  d[p]=aa;d[rc(p)]=aa
 probes[sub]=d
out=[]
for r in rows:
 m=re.match(r'^(.*?)-(\d+)$',r['sample_alias'])
 if not m:continue
 patient,time=m.group(1),int(m.group(2))
 sub='PA_H1N1pdm' if 'H1N1pdm' in r['experiment_title'] else 'PA_H3N2'
 path=f"ena/PRJNA573567/fastq_r1/{r['run_accession']}_1.fastq.gz"
 if not os.path.exists(path):continue
 d=probes[sub];counts=Counter();total=0;amb=0
 with gzip.open(path,'rt') as f:
  for n,line in enumerate(f):
   if n%4!=1:continue
   s=line.strip().upper();total+=1;hits=set()
   for i in range(len(s)-16):
    aa=d.get(s[i:i+17])
    if aa:hits.add(aa)
   if len(hits)==1:counts[next(iter(hits))]+=1
   elif len(hits)>1:amb+=1
 pos=sum(counts.values())
 out.append(dict(run=r['run_accession'],patient=patient,timepoint=time,subtype=sub,total_reads=total,probe_positive=pos,ambiguous_probe_reads=amb,
  I_count=counts['I'],I_fraction=counts['I']/pos if pos else None,alt_calls=';'.join(f'{k}:{v}' for k,v in sorted(counts.items()) if k!='I'),
  alt_fraction=';'.join(f'{k}:{v/pos:.5f}' for k,v in sorted(counts.items()) if k!='I' and pos)))
import pandas as pd
x=pd.DataFrame(out).sort_values(['patient','timepoint']);x.to_csv('ena/PRJNA573567/i38_screen.tsv',sep='\t',index=False)
print('runs',len(x),'probe-positive reads',x.probe_positive.sum(),'median depth',x.probe_positive.median())
print('\nRuns with non-I fraction >=1%:')
y=x[x.alt_calls.fillna('')!=''].copy();y['max_alt']=y.alt_fraction.map(lambda s:max([float(z.split(':')[1]) for z in s.split(';')]) if s else 0)
print(y[y.max_alt>=.01][['run','patient','timepoint','subtype','probe_positive','I_fraction','alt_calls','alt_fraction']].to_string(index=False))
print('\nSerial patient summaries:')
for p,g in x.groupby('patient'):
 if len(g)>1:
  print(p,g.subtype.iloc[0],[(int(r.timepoint),int(r.probe_positive),round(r.I_fraction,4) if r.I_fraction==r.I_fraction else None,r.alt_calls) for _,r in g.iterrows()])
