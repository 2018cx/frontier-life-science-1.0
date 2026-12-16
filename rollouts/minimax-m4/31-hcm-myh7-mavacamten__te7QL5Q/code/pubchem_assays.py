"""Inventory PubChem assay records for mavacamten and record provenance.

This is an exclusion audit: records whose source is ChEMBL are not used as
evidence because the task forbids ChEMBL activity/mechanism queries.
"""
import requests,netutil,json,pandas as pd,time
D='/app/data'
aids=requests.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/mavacamten/aids/JSON',timeout=60).json()['InformationList']['Information'][0]['AID']
rows=[]
for aid in aids:
 r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/summary/JSON',timeout=60)
 try:
  s=r.json()['AssaySummaries']['AssaySummary'][0]
  rows.append({'aid':aid,'source_name':s.get('SourceName'),'source_id':s.get('SourceID'),'name':s.get('Name'),'excluded_from_evidence':s.get('SourceName')=='ChEMBL'})
 except Exception as e:
  rows.append({'aid':aid,'source_name':None,'source_id':None,'name':None,'excluded_from_evidence':True,'error':repr(e)})
df=pd.DataFrame(rows);df.to_csv(D+'/pubchem_mavacamten_assay_inventory.tsv',sep='\t',index=False)
print(df.to_string(index=False))
print('\nnon-ChEMBL records:',int((~df.excluded_from_evidence).sum()),'ChEMBL records:',int(df.excluded_from_evidence.sum()))
