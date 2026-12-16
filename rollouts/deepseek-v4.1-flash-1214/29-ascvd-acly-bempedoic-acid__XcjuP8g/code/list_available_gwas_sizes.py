import sys,requests,re,time,json; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
for trait in ['LDL cholesterol','coronary artery disease','myocardial infarction']:
 r=requests.get('https://www.ebi.ac.uk/gwas/rest/api/v2/studies',params={'diseaseTrait':trait,'size':100},timeout=60); ss=r.json()['_embedded']['studies']
 print('\nTRAIT',trait)
 for s in ss:
  if not s.get('full_summary_stats_available'):continue
  base=s.get('full_summary_stats','').replace('http://','https://')
  try:
   rr=requests.get(base,timeout=30); links=re.findall(r'href="([^"]+)"',rr.text); gz=[x for x in links if x.endswith('.gz')]
   # check files <=100MB and harmonised first
   for g in gz[:2]:
    if any(k in g for k in ['harmonised/','h.tsv','buildGRCh','LDL','CAD','MI','ldl','cad']):
     h=requests.head(base.rstrip('/')+'/'+g,timeout=30); sz=int(h.headers.get('content-length') or 0)
     if sz and sz<120_000_000: print(s['accession_id'],sz,g,s.get('initial_sample_size','')[:55])
  except Exception as e: pass
