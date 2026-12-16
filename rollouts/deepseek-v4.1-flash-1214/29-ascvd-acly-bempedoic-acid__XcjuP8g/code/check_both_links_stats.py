#!/usr/bin/env python3
import json,math,statistics,os
# 1. GTEx median TPM
med=json.load(open('/app/data/raw/gtex_acly_median.json'))
vals={r['tissueSiteDetailId']:r['median'] for r in med}
for t in ['Liver','Muscle_Skeletal','Artery_Aorta','Artery_Coronary','Artery_Tibial','Heart_Left_Ventricle','Whole_Blood','Cells_Cultured_fibroblasts']:
 print('TPM',t,vals.get(t))
print('median across 54 tissues',statistics.median(vals.values()),'artery median',statistics.median([vals[x] for x in vals if x.startswith('Artery_')]))
# 2. GTEx eQTL API
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json'))
from collections import defaultdict
by=defaultdict(list)
for x in eq:by[x['tissueSiteDetailId']].append(x)
print('eQTL total records',len(eq),'tissues',len(by))
for t in ['Artery_Coronary','Artery_Tibial','Liver','Heart_Left_Ventricle','Thyroid']:
 a=sorted(by.get(t,[]),key=lambda z:z['pValue'])
 print('eQTL',t,len(a),a[0]['snpId'] if a else None,a[0]['pValue'] if a else None,a[0]['nes'] if a else None)
# 3. Raw Artery Coronary file
rows=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f: rows.append(dict(zip(h,l.rstrip().split('\t'))))
print('raw ACLY autosomal gene-body rows',len(rows),'minp',min(float(r['pvalue']) for r in rows),'p<0.05',sum(float(r['pvalue'])<0.05 for r in rows))
# 4. Struct stats and bempedoic search
pdb_dir='/app/data/raw/pdb'; acly=[]; bem=[]
for fn in os.listdir(pdb_dir):
 if fn.endswith('.json'):
  d=json.load(open(pdb_dir+'/'+fn)); title=d.get('struct',{}).get('title',''); e=d.get('rcsb_entry_info',{})
  if 'ATP CITRATE LYASE' in title.upper() or 'ACLY' in title.upper(): acly.append((fn[:-5],e.get('experimental_method'),e.get('resolution_combined'),title))
  if 'bempedoic' in title.lower(): bem.append((fn[:-5],e.get('experimental_method'),e.get('resolution_combined'),title))
print('ACLY structures',len(acly),'bempedoic structures',len(bem),bem)
# 5. GWAS associations from GCST90081466 manually computed
import gzip
p='/app/data/raw/gwas/GCST90081466.tsv.gz'; reg=[]; alln=0
with gzip.open(p,'rt') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  alln+=1
  d=dict(zip(h,line.rstrip().split('\t')))
  if d.get('chromosome')=='17':
   pos=int(d['base_pair_location'])
   if 40000000<=pos<=40100000: reg.append(d)
print('GCST90081466 rows',alln,'ACLY 100kb window rows',len(reg),'minp',min(float(x['p_value']) for x in reg) if reg else None,'sig5e-8',sum(float(x['p_value'])<5e-8 for x in reg))
