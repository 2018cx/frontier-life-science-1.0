#!/usr/bin/env python3
import sys,json,gzip,math,statistics
sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Load CAD GWAS in GRCh38 (file header buildGRCh38)
p='/app/data/raw/gwas/GCST90081466.tsv.gz'
rows=[]
with gzip.open(p,'rt') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  d=dict(zip(h,line.rstrip().split('\t')))
  if d.get('chromosome')=='17':
   pos=int(d['base_pair_location'])
   if 41850000<=pos<=41950000: rows.append(d)
print('CAD rows in ACLY +/- 54kb (GRCh38)',len(rows))
if rows:
 best=sorted(rows,key=lambda x:float(x['p_value']))[:10]
 for d in best: print(d['Name'],d['odds_ratio'],d['p_value'],d['effect_allele_frequency'])
 print('minp',best[0]['p_value'],'p<5e-8',sum(float(x['p_value'])<5e-8 for x in rows),'p<0.05',sum(float(x['p_value'])<0.05 for x in rows))
# direct lookup of GTEx top proxies by rs ID -> get Ensembl GRCh38 pos and alleles, then match CAD row exact
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
top=sorted([x for x in eq if x['tissueSiteDetailId']=='Artery_Tibial'],key=lambda z:z['pValue'])[:25]
cadpos={int(d['base_pair_location']):d for d in rows}
import requests
for x in top[:10]:
 rs=x['snpId']
 try:
  v=requests.get('https://rest.ensembl.org/variation/human/'+rs,params={'content-type':'application/json'},timeout=30).json()
  m=[z for z in v.get('mappings',[]) if z.get('assembly_name')=='GRCh38']
  if m:
   pos=m[0]['start']; d=cadpos.get(pos)
   print('proxy',rs,x['pValue'],x['nes'],'pos',pos,'CAD',d['odds_ratio'] if d else None,d['p_value'] if d else None,d['Name'] if d else None)
 except Exception as e: print('err',rs,type(e).__name__)
