import requests,json,collections,os
import pandas as pd
BASE='/app'
# Data tables under assay groups; require same identical SID/CID 3672 and same activity unit.
index=json.load(open(BASE+'/analysis/CID3672_ptgs_assays.json'))
rows=[]
for x in index:
 if x['SID']!='103174500' or x['CID']!='3672' or x['Activity Name']!='IC50' or not x['Activity Value [uM]']:continue
 rows.append(x)
# Only the explicitly selected matched conditions, prohibit scanner interference from query text.
chosen=[('DrugMatrix AA substrate',['625243','625244']),('AA/12-HHT HPLC',['614601','614602']),('EIA A',['494634','494635']),('EIA B',['603428','603429']),('pair A',['161680','160237']),('pair B',['587448','587449'])]
result=[]
for label,ids in chosen:
 for a in ids:
  desc=json.load(open(f'{BASE}/data/raw/AID{a}_data.json'))
  matched=[z for z in desc['PC_AssaySubmit']['data'] if z['sid']==103174500 and any(e['tid']==2 and e['value'].get('sval')=='IC50' for e in z['data'])]
  if not matched:raise Exception((a,'no row'))
  for row in matched:
   vals={e['tid']:next(iter(e['value'].values())) for e in row['data']}
   result.append({'pair':label,'AID':a,'SID':row['sid'],'IC50_uM':vals[1],'IC50_nM':vals[4],'unit':vals.get(5,vals.get(6)),'depositor_outcome':row['outcome']})
df=pd.DataFrame(result);dfs=[]
for label,g in df.groupby('pair',sort=False):
 if len(g)!=2:continue
 mult=g.IC50_uM.max()/g.IC50_uM.min();dfs.append({'pair':label,'IC50_uM':';'.join([str(x) for x in g.IC50_uM]),'AIDs':';'.join(g.AID),'max/min':mult,'direction_annotation': 'ratio can exclude neither potency nor condition differences','replicate_number':len(g)})
df.to_csv(BASE+'/analysis/tables/ibuprofen_potency_selected_paired_assays.csv',index=False)
pd.DataFrame(dfs).to_csv(BASE+'/analysis/tables/ibuprofen_potency_ratio.csv',index=False)
print(df.to_string(index=False));print(pd.DataFrame(dfs).to_string(index=False))
# All data used for overview distribution. Count only non-empty matching IC50 rows (SID duplicate activity rows prohibited).
allrows=pd.DataFrame(rows)
# Print 45 raw targets used in primary distribution (include all allowed assay raw measurements with repeat).
print('Unique matched IC50 rows in PTGS assay subset',allrows.shape)
# no pooling unknown methods; per-target per-study median gives conservative descriptive context table.
allrows['uM']=allrows['Activity Value [uM]'].astype(float)
allrows['pmid']=allrows['PubMed ID'].fillna('')
allrows['target']=allrows['Target Accession']
ret=allrows.groupby(['pmid','target'],dropna=False).uM.agg(['count','median','min','max']).reset_index()
ret.to_csv(BASE+'/analysis/tables/ibuprofen_public_assay_context_by_study_and_target.csv',index=False)
print('Per target/per Pubmed context n',len(ret));print(ret.to_string(index=False))
