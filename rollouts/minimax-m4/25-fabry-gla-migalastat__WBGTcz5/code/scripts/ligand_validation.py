#!/usr/bin/env python3
import json,gzip,xml.etree.ElementTree as ET,pandas as pd,os
OUT='/app/analysis/results'
entries={'3S5Y':'GLA WT','3TV8':'GLA D170A','3THD':'GLB1 WT','4DO5':'NAGA N201Q','7QQG':'MYORG WT','4UFM':'mouse Galc WT'}
rows=[]
for eid,label in entries.items():
 d=json.load(open(f'/app/analysis/raw/rcsb_dgj_entries/{eid}.json')) if os.path.exists(f'/app/analysis/raw/rcsb_dgj_entries/{eid}.json') else json.load(open(f'/app/analysis/raw/rcsb_entries/{eid}.json'))
 info=d.get('rcsb_entry_info',{}); ref=(d.get('refine') or [{}])[0]
 root=ET.fromstring(gzip.open(f'/app/analysis/raw/rcsb_dgj_validation/{eid}_validation.xml.gz','rb').read())
 for x in root.iter('ModelledSubgroup'):
  if x.get('resname')!='DGJ': continue
  rows.append(dict(entry=eid,protein=label,resolution_A=info.get('resolution_combined',[None])[0],R_work=ref.get('ls_R_factor_R_work'),R_free=ref.get('ls_R_factor_R_free'),
   chain=x.get('chain'),ligand_resid=x.get('resnum'),occupancy=x.get('avgoccu'),RSCC=x.get('rscc'),RSR=x.get('rsr'),EDIAm=x.get('EDIAm'),OPIA=x.get('OPIA')))
df=pd.DataFrame(rows)
for c in ['resolution_A','R_work','R_free','occupancy','RSCC','RSR','EDIAm','OPIA']:
 df[c]=pd.to_numeric(df[c],errors='coerce')
df.to_csv(f'{OUT}/DGJ_ligand_validation.tsv',sep='\t',index=False)
print(df.to_string(index=False))
print('\nSummary')
print(df.groupby('protein').agg(n_copies=('RSCC','size'),min_RSCC=('RSCC','min'),max_RSR=('RSR','max'),min_EDIAm=('EDIAm','min'),resolution_A=('resolution_A','first')).reset_index().to_string(index=False))
