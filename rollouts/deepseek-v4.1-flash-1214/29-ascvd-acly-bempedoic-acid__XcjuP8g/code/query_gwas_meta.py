import sys,requests,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
out={}
for trait in ['LDL cholesterol','coronary artery disease','myocardial infarction']:
 es=[]; size=50; page=0
 while True:
  r=requests.get('https://www.ebi.ac.uk/gwas/rest/api/v2/studies',params={'diseaseTrait':trait,'size':size,'page':page},timeout=60)
  if r.status_code!=200: print(trait,r.status_code,r.text[:300]); break
  ss=r.json().get('_embedded',{}).get('studies',[])
  es.extend(ss)
  print(trait,'page',page,'n',len(ss))
  if len(ss)<size: break
  page+=1
 out[trait]=es
 open('/app/data/raw/gwas_studies_'+trait.replace(' ','_')+'.json','w').write(json.dumps(es,indent=2))
 for s in es[:100]:
  if s.get('full_summary_stats_available'):
   print(trait,s.get('accession_id'),s.get('pubmed_id'),s.get('snp_count'),s.get('initial_sample_size','')[:80],s.get('full_summary_stats','')[:100])
