import requests,json,time,concurrent.futures,os
base='https://www.ebi.ac.uk/gwas'
for trait in ['serum urate','gout']:
 r=requests.get(base+'/api/search',params={'q':trait,'resourcename':'study','rows':500},timeout=60)
 docs=r.json()['response']['docs']
 accs=sorted({d['accessionId'] for d in docs if d.get('accessionId')})
 print(trait,'accessions',len(accs))
 def get(acc):
  try:
   rr=requests.get(base+'/rest/api/v2/studies/'+acc,timeout=45)
   return acc,rr.status_code,rr.json()
  except Exception as e: return acc,0,{'error':str(e)}
 with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
  rows=list(ex.map(get,accs))
 os.makedirs('/app/analysis/gwas_meta',exist_ok=True)
 for acc,status,d in rows:
  json.dump(d,open('/app/analysis/gwas_meta/'+acc+'.json','w'),indent=2)
 for acc,status,d in rows:
  dt=d.get('disease_trait') or d.get('diseaseTrait') or ''
  print(acc,status,d.get('full_summary_stats_available'),dt,'|',d.get('initial_sample_size'))
