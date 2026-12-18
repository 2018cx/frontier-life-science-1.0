import requests, json, time
s=requests.Session()
def get(url,timeout=40):
 for i in range(5):
  try:
   r=s.get(url,timeout=timeout); r.raise_for_status(); return r
  except Exception as e:
   if i==4: raise
   time.sleep(2)
# CIDs: salbutamol 2083, ADRB2 canonical antagonist? separate beta assay probes later
cids={'salbutamol':2083}
for name,cid in cids.items():
 r=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/aids/JSON')
 aids=r.json()['InformationList']['Information'][0]['AID']
 print(name,'n_assays',len(aids))
 keep=[]
 for aid in aids:
  try:
   d=get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/JSON',timeout=30).json()
   desc=d['PC_AssaySubmit']['assay']['descr']
   name2=desc.get('name','')
   low=(name2+' '+' '.join(desc.get('description',[]))).lower()
   if any(k in low for k in ['beta','adrenergic','broncho','airway','isoprenaline','albuterol','salbutamol','cyclic amp','camp']):
    src=desc.get('aid_source',{}).get('db',{}).get('name','')
    keep.append((aid,name2,src))
    print(aid,name2,src,flush=True)
  except Exception as e:
   pass
 with open('/app/analysis/pubchem_salbutamol_relevant_assays.json','w') as f: json.dump(keep,f,indent=2)
 print('kept',len(keep))
