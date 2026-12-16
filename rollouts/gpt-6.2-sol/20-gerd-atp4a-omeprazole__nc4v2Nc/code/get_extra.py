import requests,concurrent.futures,pathlib
q={'thiols-meta':'Keeling 1986 acid activation substituted benzimidazoles essential inhibition parietal cell 88 389','direct-meta':'gastric H K ATPase omeprazole radiolabeled binding cysteine immunoblot ATPase omeprazole gastric rat','jgp-meta':'Sachs Spenney Chang gastric vesicles H K exchange proton uptake ATP 1976','sachs99-meta':'Shin Sachs covalent binding omeprazole Cys813 gastric acid inhibition primary experiment'}
def f(x):
 k,u=x
 try:
  z=requests.get('https://api.crossref.org/works',params={'query.bibliographic':u,'rows':4,'select':'title,DOI,link'},timeout=10); print(k,z.status_code,flush=True)
  for j in z.json()['message']['items']: print(k,j['title'],j['DOI'],[m['URL'] for m in j.get('link',[])],flush=True)
 except Exception as e: print(k,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,q.items()))
