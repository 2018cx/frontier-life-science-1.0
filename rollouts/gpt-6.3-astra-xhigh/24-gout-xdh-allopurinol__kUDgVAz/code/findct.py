import requests,concurrent.futures,sys,re
def search(q):
 try:
  d=requests.get('https://clinicaltrials.gov/api/v2/studies',params={'query.term':q,'filter.advanced':'AREA[HasResults]true','pageSize':250,'fields':'NCTId,BriefTitle,OutcomeMeasuresModule'},timeout=40).json();
  for s in d['studies']:
   p=s['protocolSection']['identificationModule']; os=s.get('resultsSection',{}).get('outcomeMeasuresModule',{}).get('outcomeMeasures',[])
   out=[(i,o.get('title','')[:95]) for i,o in enumerate(os) if re.search(r'\bxanthine|hypoxanthine|oxy?purinol|oxipurinol|crystal|DECT|double contour|deposit|ultrasound|tophus|tophi|urate volume|gout flare',str(o.get('title',''))+' '+str(o.get('classes',''))[:800],re.I)]
   if out:print(p['nctId'],p['briefTitle'][:80],out[:12],flush=True)
  if not d['studies']:print(q,'NO')
 except Exception as e:print(q,e,str(d)[:100] if 'd' in locals() else '')
with concurrent.futures.ThreadPoolExecutor(5) as pool:list(pool.map(search,sys.argv[1:]))
