#!/usr/bin/env python3
import json,pandas as pd,numpy as np,collections
g=pd.read_csv('/app/analysis/data/gwas_hypertension_CACNA1C_exome_GRCh38.tsv',sep='\t')
v=json.load(open('/app/analysis/data/vep_cacna1c_hypertension_results.json'))
rank={'HIGH':4,'MODERATE':3,'LOW':2,'MODIFIER':1}
rows=[]
for x in v:
 cs=[c for c in x.get('transcript_consequences',[]) if c.get('gene_symbol')=='CACNA1C']
 if not cs:
  rows.append({'pos':x['start'],'other':x['allele_string'].split('/')[0],'effect':x['allele_string'].split('/')[1],'cacna1c_impact':'none','consequences':'none','amino_acids':None,'protein_start':None}); continue
 best=max(cs,key=lambda c:(rank.get(c.get('impact'),0),len(c.get('consequence_terms',[]))))
 terms=sorted({t for c in cs for t in c.get('consequence_terms',[])})
 rows.append({'pos':x['start'],'other':x['allele_string'].split('/')[0],'effect':x['allele_string'].split('/')[1],'cacna1c_impact':best.get('impact'),'consequences':','.join(terms),'amino_acids':best.get('amino_acids'),'protein_start':best.get('protein_start')})
a=pd.DataFrame(rows)
m=g.merge(a,left_on=['base_pair_location','other_allele','effect_allele'],right_on=['pos','other','effect'],how='left')
print('variants',len(m),'annotated',m.cacna1c_impact.notna().sum())
print('impact counts',m.cacna1c_impact.value_counts(dropna=False).to_dict())
print('consequence counts')
print(m.consequences.value_counts().to_string())
pa=m[m.cacna1c_impact.isin(['HIGH','MODERATE'])]
print('\nprotein-altering variants',len(pa),'p<0.05',int((pa.p_value<.05).sum()),'min p',pa.p_value.min())
print(pa.sort_values('p_value')[['Name','effect_allele_frequency','odds_ratio','ci_lower','ci_upper','p_value','cacna1c_impact','consequences','amino_acids','protein_start']].to_string(index=False))
# ACAT combines p-values without requiring independence; use it as a gene-level rare-variant screen.
def acat(ps):
 ps=np.clip(np.asarray(ps,float),1e-300,1-1e-16); t=np.tan((0.5-ps)*np.pi).mean(); return 0.5-np.arctan(t)/np.pi,t
for label,z in [('all',m),('protein_altering',pa),('HIGH',m[m.cacna1c_impact=='HIGH']),('MODERATE',m[m.cacna1c_impact=='MODERATE'])]:
 p_acat,t_acat=acat(z.p_value); print('ACAT',label,'n',len(z),'statistic',t_acat,'p',p_acat)
print('\nall variants p<0.05',int((m.p_value<.05).sum()),'of',len(m))
# gene-level Fisher/stouffer not valid due LD/related variants; report no aggregation
m.to_csv('/app/analysis/results/hypertension_exome_CACNA1C_annotated.tsv',sep='\t',index=False)
