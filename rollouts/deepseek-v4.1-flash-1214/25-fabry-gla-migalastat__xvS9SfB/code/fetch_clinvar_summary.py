import sys,json,urllib.request,urllib.parse,time,os
sys.path.insert(0,'/app/analysis'); import netfetch
ids=json.load(open('/app/analysis/clinvar_esearch.json'))['esearchresult']['idlist']
path='/app/analysis/clinvar_esummary_all.json'
out=json.load(open(path)) if os.path.exists(path) else {}
for i in range(0,len(ids),25):
 chunk=[x for x in ids[i:i+25] if x not in out]
 if not chunk: continue
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?'+urllib.parse.urlencode({'db':'clinvar','id':','.join(chunk),'retmode':'json'})
 for attempt in range(5):
  try:
   d=json.loads(netfetch.fetch(u))
   if 'result' not in d: raise RuntimeError(str(d)[:300])
   out.update({k:d['result'][k] for k in d['result'].get('uids',[])})
   break
  except Exception as e:
   print('retry',i,attempt,e,flush=True); time.sleep(3*(attempt+1))
 else: raise
 json.dump(out,open(path,'w'))
 print(i,len(out),flush=True); time.sleep(.7)
g={k:v for k,v in out.items() if any(x.get('symbol')=='GLA' for x in v.get('genes',[]))}
json.dump(g,open('/app/analysis/clinvar_esummary_gla.json','w'))
print('GLA',len(g))
