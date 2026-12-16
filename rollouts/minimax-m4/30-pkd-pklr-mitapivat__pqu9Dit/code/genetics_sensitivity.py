#!/usr/bin/env python3
import json,collections,math
from scipy.stats import fisher_exact,mannwhitneyu
C=json.load(open('/app/data/raw/clinvar_pkLR_20261208.json')); G=json.load(open('/app/data/raw/gnomad_pkLR_gene.json'))['data']['gene']; gm={(v['chrom'],int(v['pos']),v['ref'],v['alt']):v for v in G['variants']}
def cat(s):
 s=(s or '').lower().replace(' ','_')
 if s in ['pathogenic','likely_pathogenic','pathogenic/likely_pathogenic']: return 'P/LP'
 if s in ['benign','likely_benign','benign/likely_benign']: return 'B/LB'
 return 'other'
def af(v):
 j=v.get('joint') or {}; return (j.get('ac') or 0)/(j.get('an') or 1) if j.get('an') else None
def is_protein_altering(mc):
 mc=mc or ''
 return any(x in mc for x in ['missense_variant','frameshift_variant','nonsense','splice_donor_variant','splice_acceptor_variant','inframe_deletion','start_lost','stop_lost'])
rows=[]
for r in C:
 v=gm.get((r['CHROM'],int(r['POS']),r['REF'],r['ALT']))
 rows.append({'cat':cat(r.get('CLNSIG')),'present':v is not None,'af':af(v) if v else None,'protein':is_protein_altering(r.get('MC')),'pkdef':'Deficiency_of_pyruvate_kinase' in (r.get('CLNDN') or '')})
for label,pred in [('all',lambda x:True),('protein_altering',lambda x:x['protein']),('pkdef_trait',lambda x:x['pkdef']),('pkdef_protein',lambda x:x['pkdef'] and x['protein'])]:
 print('\n',label)
 for c in ['P/LP','B/LB']:
  xs=[x for x in rows if pred(x) and x['cat']==c]; p=[x for x in xs if x['present']]; a=[x['af'] for x in p if x['af'] is not None]
  print(c,'n',len(xs),'present',len(p),'max',max(a) if a else None,'median',sorted(a)[len(a)//2] if a else None)
 pl=[x for x in rows if pred(x) and x['cat']=='P/LP']; bl=[x for x in rows if pred(x) and x['cat']=='B/LB']
 if pl and bl:
  a=sum(x['present'] for x in pl);b=len(pl)-a;c=sum(x['present'] for x in bl);d=len(bl)-c
  print('fisher presence',a,b,c,d,fisher_exact([[a,b],[c,d]]))
  x=[z['af'] for z in pl if z['present'] and z['af'] is not None];y=[z['af'] for z in bl if z['present'] and z['af'] is not None]
  if x and y: print('mwu af',len(x),len(y),mannwhitneyu(x,y,alternative='two-sided'))
# permutation test difference in median log10 AF among present protein-altering P/LP vs B/LB
import numpy as np
rng=np.random.default_rng(7)
pl=np.array([x['af'] for x in rows if x['protein'] and x['cat']=='P/LP' and x['present'] and x['af'] is not None]); bl=np.array([x['af'] for x in rows if x['protein'] and x['cat']=='B/LB' and x['present'] and x['af'] is not None])
obs=np.median(np.log10(pl))-np.median(np.log10(bl)); comb=np.concatenate([pl,bl]); n=len(pl); B=200000
cnt=0
for _ in range(B):
 perm=rng.permutation(comb); d=np.median(np.log10(perm[:n]))-np.median(np.log10(perm[n:]))
 if abs(d)>=abs(obs): cnt+=1
print('\nPERMUTATION protein-altering median log10 AF difference',obs,'p',cnt/B,'n',n,len(bl))
