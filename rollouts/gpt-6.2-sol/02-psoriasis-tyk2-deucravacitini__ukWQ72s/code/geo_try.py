import requests,concurrent.futures
ids=['GSE146102','GSE146103','GSE216458','GSE299638','GSE252010']
def f(i):
 u='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi'
 try:
  r=requests.get(u,params={'acc':i,'targ':'all','form':'text','view':'full'},timeout=18);print(i,r.status_code,len(r.content),flush=True)
  if r.ok:open(i+'.geo','wb').write(r.content)
 except Exception as e:print(i,e,flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,ids))
