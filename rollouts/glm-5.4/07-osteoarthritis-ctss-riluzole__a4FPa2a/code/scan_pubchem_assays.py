import requests,json,concurrent.futures,re,pandas as pd,time
aids=json.load(open('/app/data/riluzole_aids.json'))['InformationList']['Information'][0]['AID']
def get(batch):
 url='https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/'+','.join(map(str,batch))+'/description/JSON'
 for attempt in range(3):
  try:
   r=requests.get(url,timeout=90);r.raise_for_status();j=r.json()
   rows=[]
   for c in j.get('PC_AssayContainer',[]):
    d=c['assay']['descr'];text=' '.join(d.get('description',[])+d.get('protocol',[]))
    rows.append({'aid':d['aid']['id'],'name':d.get('name',''),'text':text})
   return rows
  except Exception as e:
   if attempt==2:return [{'aid':a,'name':'ERROR '+str(e),'text':''} for a in batch]
   time.sleep(2)
batches=[aids[i:i+100] for i in range(0,len(aids),100)]
rows=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=2) as ex:
 for i,x in enumerate(ex.map(get,batches)):
  rows.extend(x);print('BATCH',i+1,'of',len(batches),'total',len(rows),flush=True)
df=pd.DataFrame(rows);df.to_pickle('/app/data/pubchem_riluzole_assay_descriptions.pkl')
small=df[['aid','name']];small.to_csv('/app/data/pubchem_riluzole_assay_names.csv',index=False)
pat=re.compile(r'cathepsin|\bCTSS\b|cysteine protease',re.I)
m=df[df.text.str.contains(pat,regex=True)|df.name.str.contains(pat,regex=True)]
m.to_csv('/app/data/pubchem_riluzole_cathepsin_assays.csv',index=False)
print('MATCHES',m[['aid','name']].to_string(index=False))
print('ERRORS',df[df.name.str.startswith('ERROR')].shape[0])
