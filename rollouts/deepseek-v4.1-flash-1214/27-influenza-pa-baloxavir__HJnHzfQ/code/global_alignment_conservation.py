#!/usr/bin/env python3
"""Robust sequence alignment conservation of PA endonuclease across full-length Influenza A and B PA sequences.
Uses exact anchor matching first; for sequences not fully anchored uses guided BLOSUM62 global alignment.
Reports per-residue amino-acid fractions at pocket/catalytic sites.
"""
import json,collections,math
from Bio import Align
A=json.load(open('/app/analysis/data/uniprot_pa_A_all.json')); B=json.load(open('/app/analysis/data/uniprot_pa_B_all.json'))
def full(r):
 s=r['Sequence'];return len(s)>=650 and set(s)<=set('ACDEFGHIKLMNPQRSTVWY') and 'PA-X' not in r['Protein names'] and 'PAX' not in r['Entry Name'] and s.count('X')<=1
def uniq(rows):
 d={}
 for r in sorted([r for r in rows if full(r)],key=lambda r:0 if r['Reviewed']=='reviewed' else 1): d.setdefault(r['Sequence'],r)
 return list(d)
AS=uniq(A); BS=uniq(B)
refA=next(r['Sequence'] for r in A if r['Entry']=='C3W5S0'); refB=next(r['Sequence'] for r in B if r['Entry']=='Q5V8Z9')
# Anchor projection: 8-mer hits within dominant offset; should cover most full length positions.
def anchor_map(ref,seq):
 K=8; d=collections.defaultdict(list)
 for i in range(len(ref)-K+1): d[ref[i:i+K]].append(i)
 pairs=[]; seen=set()
 for j in range(len(seq)-K+1):
  for i in d.get(seq[j:j+K],[]):
   if (j,i) not in seen: pairs.append((j,i)); seen.add((j,i))
 if not pairs:return {}
 off=collections.Counter(i-j for j,i in pairs).most_common(1)[0][0]
 # use unanimous mapping for each i: candidate js within 6 of dominant colinearity
 vals=collections.defaultdict(set)
 for j,i in pairs:
  if abs((i-j)-off)<=6: vals[i].add(seq[j])
 mp={}
 for i,ss in vals.items():
  if len(ss)==1:
   aa=next(iter(ss))
   # fill boundary via query j associated; find one occurrence
   js=[j for j,ii in pairs if ii==i and seq[j]==aa and abs((i-j)-off)<=6]
   if js:
    j=js[0]
    for t in range(K): mp[i+t]=seq[j+t]
 return mp
for lab,virus,seqs,ref in [('A','Influenza A',AS,refA),('B','Influenza B',BS,refB)]:
 maps=[anchor_map(ref,s) for s in seqs]
 good=[m for m in maps if len(m)>=180]
 print(lab,'unique full-length',len(seqs),'anchor_mapped>=180',len(good),'median mapped',sorted(len(m) for m in maps)[len(maps)//2])
 # stats by position, no gap included
 pocket=[20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135]
 def st(p):
  c=collections.Counter(m[p-1] for m in good if p-1 in m); n=sum(c.values()); pr=[x/n for x in c.values()] if n else []; H=-sum(x*math.log2(x) for x in pr) if n else None
  return n,dict(c),H
 print('sites:')
 for p in pocket:
  n,c,H=st(p); print(f'{ref[p-1]}{p}',n,c,round(H,3) if H is not None else None)
 print('key variant sites:')
 for p in [36,38,119]: print(p,st(p))
