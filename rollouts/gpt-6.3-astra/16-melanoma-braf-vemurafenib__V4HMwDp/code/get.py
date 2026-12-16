import requests,concurrent.futures,sys,pathlib
urls=dict(line.strip().split(' ',1) for line in open('urls') if line.strip())
def get(k):
 try:
  r=requests.get(urls[k],timeout=70);print(k,r.status_code,len(r.content),r.content[:35],flush=True)
  if r.ok:pathlib.Path(k).write_bytes(r.content)
 except Exception as e: print(k,str(e)[:100])
with concurrent.futures.ThreadPoolExecutor(10) as p:list(p.map(get,sys.argv[1:] or urls))
