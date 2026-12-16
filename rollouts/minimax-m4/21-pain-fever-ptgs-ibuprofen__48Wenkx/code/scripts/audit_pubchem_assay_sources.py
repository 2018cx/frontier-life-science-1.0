import json,pandas as pd
summ={a['AID']:a for a in json.load(open('/app/analysis/raw/pubchem_cid3672_assay_summaries.json'))}
targets=json.load(open('/app/analysis/raw/pubchem_ptgs_target_aids.json'))
ibu=set(json.load(open('/app/analysis/raw/pubchem_cid3672_aids.json'))['InformationList']['Information'][0]['AID'])
rows=[]
for target,aids in targets.items():
 for aid in sorted(set(aids)&ibu):
  a=summ[aid]
  rows.append({'target':target,'AID':aid,'source':a.get('SourceName'),'source_id':a.get('SourceID'),'name':a.get('Name')})
df=pd.DataFrame(rows)
df.to_csv('/app/analysis/out/pubchem_ibuprofen_ptgs_assay_source_audit.csv',index=False)
print('ibuprofen-linked assays',len(ibu))
for target,g in df.groupby('target'):
 print('\n',target,'intersection',len(g)); print(g.source.value_counts().to_string())
print('\ncombined source counts'); print(df.drop_duplicates('AID').source.value_counts().to_string())
