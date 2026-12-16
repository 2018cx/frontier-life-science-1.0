import requests,concurrent.futures,pathlib
p=pathlib.Path('data/raw'); p.mkdir(exist_ok=True)
q={
 'pdb':'https://data.rcsb.org/rest/v1/core/entry/7DHI',
 'pug_aids':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/aids/JSON',
 'pug_summary':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/assaysummary/CSV',
 'geo':('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'gds','term':'("airway smooth muscle" OR "bronchial smooth muscle") AND (asthma OR albuterol OR salbutamol OR isoproterenol)','retmax':100,'retmode':'json'}),
 'ct':('https://clinicaltrials.gov/api/v2/studies',{'query.term':'(methacholine OR allergen OR exercise OR bronchospasm) AND (salbutamol OR albuterol) AND AREA[HasResults]true','pageSize':100,'fields':'NCTId,BriefTitle,InterventionName,OutcomeMeasureTitle'})}
def f(x):
 k,u=x
 try:
  u,a=u if isinstance(u,tuple) else (u,{})
  r=requests.get(u,params=a,timeout=30);print(k,r.status_code,len(r.content),r.url); (p/k).write_bytes(r.content)
 except Exception as e: print(k,e)
list(concurrent.futures.ThreadPoolExecutor().map(f,q.items()))
