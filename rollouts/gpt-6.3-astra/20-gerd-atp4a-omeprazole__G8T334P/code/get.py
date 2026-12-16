import requests,concurrent.futures as cf,sys,pathlib
p=pathlib.Path('/app/analysis')
def get(s):
 n,u=s.split(maxsplit=1)
 try:
  r=requests.get(u,timeout=40); print(n,r.status_code,len(r.content),r.content[:65],flush=True)
  if r.ok:(p/n).write_bytes(r.content)
 except Exception as e:print(n,e)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(8) as ex:list(ex.map(get,open(p/sys.argv[1]).read().strip().splitlines()))
