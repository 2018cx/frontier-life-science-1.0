#!/usr/bin/env python3
import json,collections,math
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json'))
def full(r):
 s=r['Sequence'];return len(s)>=650 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and s.count('X')<=1 and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name']
rows=[];seen=set()
for r in sorted(A,key=lambda r:0 if r['Reviewed']=='reviewed' else 1):
 if full(r) and r['Sequence'] not in seen:seen.add(r['Sequence']);rows.append(r)
ref=next(r['Sequence'] for r in A if r['Entry']=='C3W5S0')
def off(ref,seq):
 K=8;d=collections.defaultdict(list)
 for i in range(len(ref)-K+1):d[ref[i:i+K]].append(i)
 co=collections.Counter()
 for j in range(len(seq)-K+1):
  for i in d.get(seq[j:j+K],[]):co[i-j]+=1
 return co.most_common(1)[0][0]
ms=[]
for r in rows:
 o=off(ref,r['Sequence']); ms.append({i:r['Sequence'][i-o] for i in range(len(ref)) if 0<=i-o<len(r['Sequence'])})
for a,b in [(1,200),(201,400),(401,600),(601,716)]:
 Hs=[]
 for p in range(a,b+1):
  c=collections.Counter(m[p-1] for m in ms if p-1 in m);n=sum(c.values());pr=[v/n for v in c.values()]
  if n>=20:Hs.append(-sum(x*math.log2(x) for x in pr))
 print(a,b,'mean_entropy',round(sum(Hs)/len(Hs),3),'median',round(sorted(Hs)[len(Hs)//2],3),'positions',len(Hs))
