import csv,math,json,urllib.request,urllib.parse
p='/app/analysis/tables/gout_GCST90077877_XDH.tsv'
r=list(csv.DictReader(open(p),delimiter='\t'))
r.sort(key=lambda x:float(x['p_value']))
for v in r[:15]:print(v)
with open('/app/analysis/tables/GCST90077877_XDH_top15.json','w') as f:json.dump(r[:15],f,indent=2)
for trait in ['uric acid','Serum uric acid','Urate levels','urate levels','uric acid levels']:
 u='https://www.ebi.ac.uk/gwas/rest/api/v2/studies?'+urllib.parse.urlencode({'disease_trait':trait,'size':500})
 try:
  d=json.load(urllib.request.urlopen(u,timeout=30))
  print('\nTRAIT',trait,d.get('page'))
  for s in d.get('_embedded',{}).get('studies',[]):
   print(s['accession_id'],s['disease_trait'],s['full_summary_stats_available'],s['initial_sample_size'],s['full_summary_stats'])
  json.dump(d,open('/app/data/raw/studies_exact_'+trait.replace(' ','_')+'.json','w'))
 except Exception as e:print(type(e).__name__,e)
