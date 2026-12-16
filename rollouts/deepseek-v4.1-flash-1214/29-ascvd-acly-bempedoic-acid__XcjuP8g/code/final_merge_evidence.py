import json,gzip,os,re,math,statistics
from collections import defaultdict
# Key numerical evidence summary
# expression
med={r['tissueSiteDetailId']:r['median'] for r in json.load(open('/app/data/raw/gtex_acly_median.json'))}
print('EXPR median TPM',len(med),'artery cor',med['Artery_Coronary'],'liver',med['Liver'],'skeletal',med['Muscle_Skeletal'])
# raw eqtl
rows=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f: rows.append(dict(zip(h,l.rstrip().split('\t'))))
print('RAW eQTL rows',len(rows),'minp',min(float(x['pvalue']) for x in rows),'N',rows[0]['an'],'p<.05',sum(float(x['pvalue'])<.05 for x in rows))
# API eqtl all tissues
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json')); by=defaultdict(list)
for x in eq:by[x['tissueSiteDetailId']].append(x)
for t in ['Artery_Coronary','Artery_Tibial','Liver','Thyroid']:
 a=sorted(by[t],key=lambda z:z['pValue']) if t in by else []
 print('EQTL',t,len(a),a[0]['snpId'] if a else '-',a[0]['pValue'] if a else '-')
# LDL GWAS GRCh38 region
g={}
with open('/app/data/raw/gwas/GCST90018961_acly_region.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t'))); g[d['rsid']]=d
print('LDL GWAS region rows',len(g),'minp',min(float(x['p_value']) for x in g.values()))
# overlap with API eQTL IDs and top
ov=set(g)&{x['snpId'] for x in eq}
print('LDL/eQTL overlapping rsids',len(ov))
top=sorted(ov,key=lambda rs:float(g[rs]['p_value']))[:10]
for rs in top:
 x=g[rs]; eqbest=sorted([z for z in eq if z['snpId']==rs],key=lambda z:z['pValue'])[0]; print('OV',rs,x['base_pair_location'],x['beta'],x['p_value'],eqbest['tissueSiteDetailId'],eqbest['pValue'],eqbest['nes'])
# CAD region direct file (apparent build discrepancy detected; check coordinate systems)
cad=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  if d.get('chromosome')=='17' and 40_000_000<=int(d['base_pair_location'])<=40_900_000: cad.append(d)
print('CAD region hg19-pos rows',len(cad),'minp',min(float(x['p_value']) for x in cad),'p<5e-8',sum(float(x['p_value'])<5e-8 for x in cad))
# bempedoic structure facts
print('Bempedoic SDF atoms',sum(1 for l in open('/app/data/raw/bempedoic_acid_3d.sdf') if len(l)>=35 and ('C' in l[31:34] or 'O' in l[31:34] or 'H' in l[31:34])))
