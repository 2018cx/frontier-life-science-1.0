import requests,concurrent.futures
ids=['GSE146102','GSE146103','GSE216458','GSE299638','GSE252010']
def f(i):
 base=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{i[:-3]}nnn/{i}'
 for n,u in [('family',base+'/soft/'+i+'_family.soft.gz'),('suppl',base+'/suppl/')]:
  try:
   r=requests.get(u,timeout=18);print(i,n,r.status_code,len(r.content),flush=True)
   if r.ok:open(i+'.'+n,'wb').write(r.content)
  except Exception as e:print(i,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,ids))
