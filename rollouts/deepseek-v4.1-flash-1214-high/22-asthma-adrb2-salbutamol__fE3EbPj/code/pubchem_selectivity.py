import requests, json, time, re
s=requests.Session()
def jget(path,timeout=45):
 for k in range(5):
  try:
   r=s.get('https://pubchem.ncbi.nlm.nih.gov/rest/pug/'+path,timeout=timeout)
   if r.status_code==200: return r.json()
   if r.status_code==404: return None
   raise Exception(f'{r.status_code} {r.text[:150]}')
  except Exception as e:
   if k==4: raise
   time.sleep(2)
# Target assay lists
lists={}
for gene in ['ADRB2','ADRB1','CHRM3']:
 d=jget(f'assay/target/genesymbol/{gene}/aids/JSON')
 lists[gene]=set(d['IdentifierList']['AID'])
 print(gene,'target_assays',len(lists[gene]))
# Salbutamol assay list
SA=jget('compound/cid/2083/aids/JSON')['InformationList']['Information'][0]['AID']
SA=set(SA)
print('salbutamol assays',len(SA))
res={}
for gene,A in lists.items():
 inter=sorted(SA & A)
 print('\n##',gene,'salbutamol intersection',len(inter),inter)
 entries=[]
 for aid in inter:
  d=jget(f'assay/aid/{aid}/JSON')
  if not d: continue
  desc=d['PC_AssaySubmit']['assay']['descr']
  e={'aid':aid,'name':desc.get('name'),'source':desc.get('aid_source',{}).get('db',{}).get('name'),'description':' '.join(desc.get('description',[]))[:1000]}
  entries.append(e)
  print(aid,e['source'],e['name'],flush=True)
 res[gene]=entries
with open('/app/analysis/pubchem_selectivity_assays.json','w') as f: json.dump(res,f,indent=2)
