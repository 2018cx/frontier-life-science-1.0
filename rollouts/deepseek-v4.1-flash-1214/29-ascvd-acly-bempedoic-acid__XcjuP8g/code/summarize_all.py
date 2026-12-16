import json,gzip,os,statistics,math
from collections import Counter,defaultdict
# GTEx expression
med={r['tissueSiteDetailId']:r['median'] for r in json.load(open('/app/data/raw/gtex_acly_median.json'))}
print('GTEx ACLY median TPM n_tissues',len(med),'range',min(med.values()),max(med.values()))
for t in ['Liver','Muscle_Skeletal','Heart_Left_Ventricle','Whole_Blood','Artery_Aorta','Artery_Coronary','Artery_Tibial','Cells_Cultured_fibroblasts']:
 print(' TPM',t,med[t])
# raw eQTL body
rows=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f: rows.append(dict(zip(h,l.rstrip().split('\t'))))
print('raw AC eQTL ACLY rows',len(rows),'min p',min(float(r['pvalue']) for r in rows),'p<0.05',sum(float(r['pvalue'])<0.05 for r in rows),'median TPM',rows[0]['median_tpm'],'N',rows[0]['an'])
# API all tissues
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json')); by=defaultdict(list)
for x in eq:by[x['tissueSiteDetailId']].append(x)
print('API eQTL records',len(eq),'tissues',len(by))
for t in ['Liver','Heart_Left_Ventricle','Artery_Tibial','Artery_Coronary']:
 a=sorted(by.get(t,[]),key=lambda z:z['pValue']); print(' API',t,'n',len(a),'minp',a[0]['pValue'] if a else None,'lead',a[0]['snpId'] if a else None,'nes',a[0]['nes'] if a else None)
# CAD
reg=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  if d.get('chromosome')=='17' and 41850000<=int(d['base_pair_location'])<=41950000: reg.append(d)
print('CAD GCST90081466 region rows',len(reg),'minp',min(float(x['p_value']) for x in reg),'p<0.05',sum(float(x['p_value'])<0.05 for x in reg),'p<5e-8',sum(float(x['p_value'])<5e-8 for x in reg))
print(' top',[(x['base_pair_location'],x['odds_ratio'],x['p_value']) for x in sorted(reg,key=lambda z:float(z['p_value']))[:3]])
# PDB
acly=[]; bem=[]
for fn in os.listdir('/app/data/raw/pdb'):
 if fn.endswith('.json'):
  d=json.load(open('/app/data/raw/pdb/'+fn)); t=d.get('struct',{}).get('title','');
  if 'ATP CITRATE LYASE' in t.upper() or 'ACLY' in t.upper(): acly.append((fn[:-5],d.get('rcsb_entry_info',{}).get('experimental_method'),d['rcsb_entry_info'].get('resolution_combined')))
  if 'bempedoic' in t.lower(): bem.append((fn[:-5],t,d.get('rcsb_entry_info',{}).get('resolution_combined')))
print('ACLY PDBs',len(acly),'Xray',sum(x[1]=='X-ray' for x in acly),'EM',sum(x[1]=='EM' for x in acly),'bempedoic PDB',bem)
# PubChem assay summary
ass=json.load(open('/app/data/raw/pubchem_assaysummary.txt'))['Table']; cols=ass['Columns']['Column']; ar=[dict(zip(cols,r['Cell'])) for r in ass['Row']]
print('PubChem summary rows',len(ar),'ACLY hits',sum(d.get('Target Accession') in ('P53396','P53396.1') or 'ACLY' in d.get('Assay Name','').upper() for d in ar),'outcomes',Counter(d.get('Activity Outcome') for d in ar))
