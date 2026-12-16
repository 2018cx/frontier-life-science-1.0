#!/usr/bin/env python3
import json,collections,math
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'));B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def full(r):
 s=r['Sequence'];return len(s)>=650 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and s.count('X')<=1 and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name']
def U(rows):
 d={}
 for r in sorted(rows,key=lambda r:0 if r['Reviewed']=='reviewed' else 1):
  if full(r): d.setdefault(r['Sequence'],r)
 return list(d.values())
def mapoff(ref,seq):
 K=8;da=collections.defaultdict(list)
 for i in range(len(ref)-K+1):da[ref[i:i+K]].append(i)
 co=collections.Counter()
 for j in range(len(seq)-K+1):
  for i in da.get(seq[j:j+K],[]): co[i-j]+=1
 off=co.most_common(1)[0][0]
 return {i:seq[i-off] for i in range(len(ref)) if 0<=i-off<len(seq)},off
for lab,rows,acc in [('A',A,'C3W5S0'),('B',B,'Q5V8Z9')]:
 ref=next(r['Sequence'] for r in rows if r['Entry']==acc);ms=[];offs=[]
 for r in U(rows):
  m,off=mapoff(ref,r['Sequence']);ms.append(m);offs.append(off)
 Hs=[];ds=[]
 for p in range(1,201):
  c=collections.Counter(m[p-1] for m in ms if p-1 in m);n=sum(c.values());pr=[v/n for v in c.values()] if n else []
  if n>=20:Hs.append(-sum(x*math.log2(x) for x in pr));ds.append(n)
 print(lab,len(ms),'mode_offsets',collections.Counter(offs).most_common(5),'mean_entropy_Nterm1-200',round(sum(Hs)/len(Hs),3),'min',round(min(Hs),3),'max',round(max(Hs),3),'min_depth',min(ds))
 for p in [36,38,41,80,108,119,120,134]: print(' ',p,dict(collections.Counter(m[p-1] for m in ms if p-1 in m)))
