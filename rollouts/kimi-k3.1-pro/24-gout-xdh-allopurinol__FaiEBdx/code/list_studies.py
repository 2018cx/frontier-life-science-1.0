import urllib.parse,urllib.request,json,time
for trait in ['urate','uric acid','gout']:
 data=urllib.parse.urlencode({'disease_trait':trait,'size':500})
 req='https://www.ebi.ac.uk/gwas/rest/api/v2/studies?'+data
 d=json.load(urllib.request.urlopen(req,timeout=120))
 studies=d.get('_embedded',{}).get('studies',[])
 json.dump(studies,open('/app/data/raw/'+trait.replace(' ','_')+'_studies.json','w'),indent=2)
 print('\nTRAIT',trait,'N',len(studies),'page',d['page'])
 for s in studies:
  if s['full_summary_stats_available']:
   print(s['accession_id'],s['disease_trait'],s['initial_sample_size'],s['full_summary_stats'])
 time.sleep(1)
