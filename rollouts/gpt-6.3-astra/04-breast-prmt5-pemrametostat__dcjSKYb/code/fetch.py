import requests,concurrent.futures as cf,json,os,hashlib
files=json.load(open('fig'))['files'];step=12000000
def run(t):
 x,s=t;n=x['size'];k=x['name'];e=min(s+step,n)-1
 for attempt in range(3):
  try:
   r=requests.get(x['download_url'],headers={'Range':f'bytes={s}-{e}'},timeout=160);assert len(r.content)==e-s+1,(r.status_code,len(r.content));
   with open(k+'.tmp','r+b') as f:f.seek(s);f.write(r.content)
   return
  except Exception as err:print(k,s,str(err)[:90],flush=True)
with cf.ThreadPoolExecutor(15) as pool:
 jobs={}
 for id in [46500376,46489063,46490878,46489771,46488025]:
  x=next(z for z in files if z['id']==id);k=x['name'];open(k+'.tmp','wb').close();jobs[k]=[pool.submit(run,(x,s)) for s in range(0,x['size'],step)]
 for k,tasks in jobs.items():
  for t in tasks:t.result()
  print(k,hashlib.file_digest(open(k+'.tmp','rb'),'md5').hexdigest()==next(x['computed_md5'] for x in files if x['name']==k),flush=True)
