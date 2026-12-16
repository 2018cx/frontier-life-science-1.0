#!/usr/bin/env python3
"""Analyze PA natural variation in a deterministic NCBI nuccore sample, using protein translation.
For each sample, compute pairwise distance to reference and report substitutions at pocket positions.
"""
import json,collections,math
A=json.load(open('/app/analysis/data/ncbi_pa_A_sample.json'))
B=json.load(open('/app/analysis/data/ncbi_pa_B_sample.json'))
for label,dat,refidx in [('A',A,None),('B',B,None)]:
 seqs=list(dat['sequences'].keys()); rows=list(dat['sequences'].values())
 print(label,'sampled',len(seqs))
 # Use 8-mer mapping to reference
 if label=='A': ref=json.load(open('/app/analysis/data/uniprot_pa_A_all.json')); ref=next(r['Sequence'] for r in ref if r['Entry']=='C3W5S0')
 else: ref=json.load(open('/app/analysis/data/uniprot_pa_B_all.json')); ref=next(r['Sequence'] for r in ref if r['Entry']=='Q5V8Z9')
 def kmer_map(refseq,seq):
  K=8;d=collections.defaultdict(list)
  for i in range(len(refseq)-K+1): d[refseq[i:i+K]].append(i)
  pairs=[]
  for j in range(len(seq)-K+1):
   for i in d.get(seq[j:j+K],[]): pairs.append((j,i))
  if not pairs:return {}
  off=collections.Counter(i-j for j,i in pairs).most_common(1)[0][0]
  mp={}
  for j,i in pairs:
   if abs((i-j)-off)<=8:
    for t in range(K): mp[i+t]=seq[j+t]
  return mp
 mp=[(r['accession'],kmer_map(ref,s)) for s,r in dat['sequences'].items()]
 mp=[(a,m) for a,m in mp if len(m)>=180]
 print(' mapped',len(mp))
 groups={'all':[m for _,m in mp]}
 # stats at selected pocket positions
 pocket=[20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135]
 def stats(ms,p):
  c=collections.Counter(m.get(p-1,'-') for m in ms); n=sum(c.values()); pr=[v/n for v in c.values()] if n else []
  H=float(-sum(x*math.log2(x) for x in pr)) if n else None
  return n,dict(c),H
 print('site variation:')
 for p in pocket:
  vals={g:stats(ms,p) for g,ms in groups.items()}
  print(p,ref[p-1],{g:(v[1],round(v[2],3) if v[2] is not None else None) for g,v in vals.items()})
 # overall n-term entropy and variants at treatment-emergent positions
 for p in [36,38,119]:
  vals={g:stats(ms,p) for g,ms in groups.items()}
  print('EMERGENT',p,ref[p-1],{g:(v[1],round(v[2],3) if v[2] is not None else None) for g,v in vals.items()})
