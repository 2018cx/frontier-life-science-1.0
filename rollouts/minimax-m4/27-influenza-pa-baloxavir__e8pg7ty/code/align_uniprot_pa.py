#!/usr/bin/env python3
import hashlib
from collections import Counter
import pandas as pd
from Bio.Align import PairwiseAligner
N=198
refs={t:''.join(open(f'uniprot/{acc}.fasta').read().splitlines()[1:]) for t,acc in [('A','C3W5S0'),('B','Q5V8Z9')]}
a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-5;a.extend_gap_score=-1
def mapal(ref,seq):
 c=a.align(ref,seq)[0].coordinates; mp={}
 for i in range(c.shape[1]-1):
  r0,r1=int(c[0,i]),int(c[0,i+1]);q0,q1=int(c[1,i]),int(c[1,i+1])
  if r1>r0 and q1>q0:
   for k in range(min(r1-r0,q1-q0)):mp[r0+k]=q0+k
 out=[];m=0
 for r in range(N):
  q=mp.get(r)
  if q is None:out.append('-')
  else:out.append(seq[q]);m+=seq[q]==ref[r]
 return ''.join(out),sum(x!='-' for x in out)/N,m/sum(x!='-' for x in out)
rows=[]
for typ in 'AB':
 d=pd.read_csv(f'uniprot/influenza_{typ}_PA_gene.tsv',sep='\t')
 d=d[d.Length.between(680,760)&~d['Protein names'].str.contains('PA-X',case=False,na=False)&d.Sequence.str.fullmatch('[ACDEFGHIKLMNPQRSTVWY]+')]
 for _,r in d.iterrows():
  al,cov,ident=mapal(refs[typ],r.Sequence)
  if cov>=.9 and ident>=.5:
   rows.append(dict(type=typ,accession=r.Entry,organism=r.Organism,length=r.Length,coverage=cov,identity=ident,alignment=al))
x=pd.DataFrame(rows);x.to_csv('uniprot/pa_nterm_alignment.tsv.gz',sep='\t',index=False,compression='gzip')
print('QC-pass records',len(x),'unique',x.groupby('type').alignment.nunique().to_dict())
for typ,g in x.groupby('type'):
 print('\n',typ)
 for pos in ([20,21,24,26,34,36,37,38,41,80,108,119,120,130,134] if typ=='A' else [20,21,24,26,34,36,37,38,41,81,85,109,120,121,131,135]):
  c=Counter(g.alignment.str[pos-1]);print(pos,refs[typ][pos-1],dict(c))
