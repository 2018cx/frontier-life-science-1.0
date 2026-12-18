import requests,json,time,os
OUT='/app/analysis/clinvar_esummaries.json'
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
s=requests.get(base+'esearch.fcgi',params={'db':'clinvar','term':'2717[geneid]','retmode':'json','retmax':10000},timeout=60).json()['esearchresult']
ids=s['idlist']; print('ids',len(ids),'count',s['count'],flush=True)
out=json.load(open(OUT)) if os.path.exists(OUT) else {}
for i in range(0,len(ids),25):
 batch=ids[i:i+25]; missing=[x for x in batch if x not in out]
 if not missing: continue
 j=None
 for attempt in range(8):
  try:
   r=requests.get(base+'esummary.fcgi',params={'db':'clinvar','id':','.join(missing),'retmode':'json'},timeout=120)
   if r.status_code==200 and 'result' in r.json():
    j=r.json()['result']; break
   print('retry',i,r.status_code,r.text[:100],flush=True)
  except Exception as e: print('retryerr',i,e,flush=True)
  time.sleep(2*(attempt+1))
 if j is None: raise RuntimeError('failed batch '+str(i))
 for k in missing: out[k]=j[k]
 json.dump(out,open(OUT,'w'))
 print(i,len(out),flush=True)
 time.sleep(1)
