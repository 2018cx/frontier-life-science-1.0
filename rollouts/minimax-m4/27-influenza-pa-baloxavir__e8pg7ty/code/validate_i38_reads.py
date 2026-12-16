#!/usr/bin/env python3
import json,gzip,os
from collections import Counter
import numpy as np
from pa_read_mapper import build_index,map_read,read_fastq,rc
ref=''.join(x.strip() for x in open('ena/PRJNA1416403/nondrug_consensus4.fasta') if not x.startswith('>'));idx=build_index(ref);pos0=132
samples={'SRR37089540':'I38L','SRR37089539':'I38L','SRR37089508':'I38L','SRR37089517':'I38V'}
rows=[]
for run,var in samples.items():
 c=Counter();qlist=[];names=set();both=0;discord=0
 r1=f'ena/PRJNA1416403/fastq/{run}_1.fastq.gz';r2=f'ena/PRJNA1416403/fastq/{run}_2.fastq.gz'
 for (s1,q1),(s2,q2) in zip(read_fastq(r1),read_fastq(r2)):
  calls=[]
  for mate,(s,q) in enumerate(((s1,q1),(s2,q2)),1):
   m=map_read(s,idx,ref)
   if not m:continue
   i=pos0-m['ref_start']+m['read_start']
   if m['read_start']<=i<m['read_end']:
    base=m['read'][i];qual=ord(q[::-1][i] if m['orientation']=='-' else q[i])-33
    calls.append((mate,m['orientation'],base,qual))
  if not calls:continue
  altbase='C' if var=='I38L' else 'G'
  altcalls=[x for x in calls if x[2]==altbase]
  if altcalls:
   names.add((s1[:20],tuple(calls)))
   for mate,ori,b,qq in altcalls:c[(mate,ori,b)]+=1;qlist.append(qq)
   if len(calls)==2:
    if all(x[2]==altbase for x in calls):both+=1
    elif any(x[2]==altbase for x in calls):discord+=1
 rows.append(dict(run=run,variant=var,alt_read_calls=sum(c.values()),R1_alt=c[(1,'+',altbase)]+c[(1,'-',altbase)],R2_alt=c[(2,'+',altbase)]+c[(2,'-',altbase)],forward_alt=c[(1,'+',altbase)]+c[(2,'+',altbase)],reverse_alt=c[(1,'-',altbase)]+c[(2,'-',altbase)],mean_alt_base_quality=float(np.mean(qlist)) if qlist else None,min_alt_base_quality=int(min(qlist)) if qlist else None,both_mates_alt_when_both_cover=both,discordant_when_both_cover=discord))
for r in rows:print(r)
import pandas as pd;pd.DataFrame(rows).to_csv('ena/PRJNA1416403/i38_read_validation.tsv',sep='\t',index=False)
