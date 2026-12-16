#!/usr/bin/env python3
"""Consequence-matched sensitivity check: ClinVar P/LP versus VUS."""
import json
from scipy.stats import fisher_exact, mannwhitneyu
C=json.load(open('/app/data/raw/clinvar_pkLR_20261208.json'))
G=json.load(open('/app/data/raw/gnomad_pkLR_gene.json'))['data']['gene']
gm={(v['chrom'],int(v['pos']),v['ref'],v['alt']):v for v in G['variants']}
def cat(s):
 s=(s or '').lower().replace(' ','_')
 if s in ['pathogenic','likely_pathogenic','pathogenic/likely_pathogenic']: return 'P/LP'
 if s=='uncertain_significance': return 'VUS'
 return 'other'
def protein(mc):
 mc=mc or ''
 return any(x in mc for x in ['missense_variant','frameshift_variant','nonsense','splice_donor_variant','splice_acceptor_variant','inframe_deletion','start_lost','stop_lost'])
def af(v):
 j=v.get('joint') or {}
 return (j.get('ac') or 0)/(j.get('an') or 1) if j.get('an') else None
rows=[]
for r in C:
 v=gm.get((r['CHROM'],int(r['POS']),r['REF'],r['ALT']))
 rows.append({'cat':cat(r.get('CLNSIG')),'protein':protein(r.get('MC')),'present':v is not None,'af':af(v) if v else None,'missense':'missense_variant' in (r.get('MC') or '')})
for label,pred in [('protein_altering',lambda x:x['protein']),('missense',lambda x:x['missense'])]:
 print('\n',label)
 for c in ['P/LP','VUS']:
  x=[r for r in rows if pred(r) and r['cat']==c]; p=[r for r in x if r['present']]; a=[r['af'] for r in p if r['af'] is not None]
  print(c,'n',len(x),'present',len(p),'max_af',max(a) if a else None,'median_af',sorted(a)[len(a)//2] if a else None)
 pl=[r for r in rows if pred(r) and r['cat']=='P/LP']; vu=[r for r in rows if pred(r) and r['cat']=='VUS']
 a=sum(r['present'] for r in pl); b=len(pl)-a; c=sum(r['present'] for r in vu); d=len(vu)-c
 print('fisher_presence',a,b,c,d,fisher_exact([[a,b],[c,d]]))
 x=[r['af'] for r in pl if r['present'] and r['af'] is not None]; y=[r['af'] for r in vu if r['present'] and r['af'] is not None]
 print('mwu_af',len(x),len(y),mannwhitneyu(x,y,alternative='two-sided'))
