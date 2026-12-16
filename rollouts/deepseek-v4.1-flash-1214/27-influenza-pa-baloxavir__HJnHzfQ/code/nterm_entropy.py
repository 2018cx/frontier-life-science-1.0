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
def km(ref,seq):
 K=8; d=collections.defaultdict(list)
 for i in range(len(ref)-K+1): d[ref[i:i+K]].append(i)
 pairs=[]
 for j in range(len(seq)-K+1):
  for i in d.get(seq[j:j+K],[]): pairs.append((j,i))
 if not pairs:return {}
 off=collections.Counter(i-j for j,i in pairs).most_common(1)[0][0]
 vals=collections.defaultdict(set)
 for j,i in pairs:
  if abs((i-j)-off)<=6: vals[i].add(seq[j])
 mp={}
 for i,ss in vals.items():
  if len(ss)==1:
   aa=next(iter(ss)); js=[j for j,ii in pairs if ii==i and seq[j]==aa and abs((i-j)-off)<=6]
   if js:
    for t in range(K): mp[i+t]=seq[js[0]+t]
 return mp
for lab,rows,acc in [('A',A,'C3W5S0'),('B',B,'Q5V8Z9')]:
 ref=next(r['Sequence'] for r in rows if r['Entry']==acc)
 ms=[km(ref,r['Sequence']) for r in U(rows)]
 ms=[m for m in ms if len(m)>=180]
 Hs=[]; ds=[]
 for p in range(1,201):
  c=collections.Counter(m[p-1] for m in ms if p-1 in m); n=sum(c.values()); pr=[v/n for v in c.values()] if n else []
  if n>=20: Hs.append(-sum(x*math.log2(x) for x in pr)); ds.append(n)
 print(lab,len(ms),'mean_entropy_Nterm1-200',round(sum(Hs)/len(Hs),3),'min',round(min(Hs),3),'max',round(max(Hs),3),'min_depth',min(ds))
