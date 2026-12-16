import requests,concurrent.futures
qs={
 'dry_fever':('https://datadryad.org/api/v2/search',{'q':'fever prostaglandin'}),
 'dry_pain':('https://datadryad.org/api/v2/search',{'q':'nociceptor prostaglandin'}),
 'cross_fever':('https://api.crossref.org/works',{'query.bibliographic':'prostaglandin production brain endothelial cells fever necessary sufficient','rows':6,'select':'title,URL,link,publisher'}),
 'cross_pain':('https://api.crossref.org/works',{'query.bibliographic':'prostaglandin E2 nociceptor sensitization DRG eLife source data hyperalgesia','rows':12,'select':'title,URL,link,publisher'}),
 'cross_drug':('https://api.crossref.org/works',{'query.bibliographic':'Warner 1999 Nonsteroid drug selectivities cyclo-oxygenase full in vitro analysis','rows':3,'select':'title,URL,link,publisher'}),
 'elife_pain':('https://api.elifesciences.org/search',{'for':'prostaglandin nociceptor'}),
 'elife_fever':('https://api.elifesciences.org/search',{'for':'prostaglandin fever'}),
 'pdb1':('https://files.rcsb.org/download/1EQG.cif',{}),
 'pdb2':('https://files.rcsb.org/download/4PH9.cif',{}),
 'sf1':('https://files.rcsb.org/download/1EQG-sf.cif',{}),
 'sf2':('https://files.rcsb.org/download/4PH9-sf.cif',{}),
}
def f(k,v):
 try:
  r=requests.get(v[0],params=v[1],timeout=15); print(k,r.status_code,len(r.content),flush=True)
  if k.startswith(('pdb','sf')):
   if r.ok: open('data/raw/'+k+'.cif','wb').write(r.content)
   return
  if not r.ok:return
  j=r.json(); open('analysis/logs/'+k+'.json','w').write(r.text)
  if k.startswith('cross'): print(k,[(i.get('title'),i.get('URL')) for i in j['message']['items']],flush=True)
  else:
   print(k,str(j)[:4500],flush=True)
 except Exception as e:print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as pool:list(pool.map(lambda i:f(*i),qs.items()))
