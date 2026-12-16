#!/usr/bin/env python3
import json,collections,math
refs={'H1N1':next(r['Sequence'] for r in json.load(open('/app/analysis/data/uniprot_pa_A_all.json')) if r['Entry']=='C3W5S0'),
      'H3N2':next(r['Sequence'] for r in json.load(open('/app/analysis/data/uniprot_pa_A_all.json')) if r['Entry']=='Q30NP4'),
      'BV':next(r['Sequence'] for r in json.load(open('/app/analysis/data/uniprot_pa_B_all.json')) if r['Entry']=='Q5V8Z9')}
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
for label in ['H1N1','H3N2','BV']:
 dat=json.load(open(f'/app/analysis/data/ncbi_pa_{label}_sample.json'))
 ref=refs[label]; maps=[]
 for seq in dat['sequences']:
  m=kmer_map(ref,seq)
  if len(m)>=180:maps.append(m)
 print('\n',label,'sample',len(dat['sequences']),'mapped',len(maps),'total_nuccore_hits',dat['total_hits'],'mean_mapped_positions',round(sum(len(m) for m in maps)/len(maps),1))
 pocket=[20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135] if label!='BV' else [20,21,24,26,34,37,38,41,80,81,108,109,119,120,121,122,130,131,134,135]
 for p in pocket:
  c=collections.Counter(m[p-1] for m in maps if (p-1) in m); n=sum(c.values()); pr=[v/n for v in c.values()] if n else []
  H=-sum(x*math.log2(x) for x in pr) if n else None
  print(f'pos {p:3d} ref {ref[p-1]} depth {n:3d} counts {dict(c)} entropy {H:.3f}' if H is not None else '')
 for p in [36,38,119,120]:
  c=collections.Counter(m[p-1] for m in maps if (p-1) in m); n=sum(c.values()); print('CHECK',p,ref[p-1],dict(c),n)
 # non-reference variants at pocket positions overall count
 nonref=collections.Counter()
 for m in maps:
  for p in pocket:
   if (p-1) in m and m[p-1]!=ref[p-1]: nonref[p]+=1
 print('non-reference pocket observations',sum(nonref.values()),'of',len(maps)*len(pocket),'by_pos',dict(nonref))
