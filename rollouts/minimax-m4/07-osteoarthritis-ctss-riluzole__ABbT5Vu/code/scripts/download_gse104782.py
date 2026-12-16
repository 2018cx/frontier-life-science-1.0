import dns_patch,requests,os,time
from concurrent.futures import ThreadPoolExecutor
acc='GSE104782'; out='/app/analysis/data/'+acc; os.makedirs(out,exist_ok=True)
text=open('/app/analysis/data/GSE104782_family.soft').read(); urls=[]
for line in text.splitlines():
 if line.startswith('!Sample_supplementary_file') and ' = ' in line:
  u=line.split(' = ',1)[1].replace('ftp://','https://')
  if u!='NONE': urls.append(u)
def get(u):
 p=os.path.join(out,u.rsplit('/',1)[1])
 if os.path.exists(p) and os.path.getsize(p)>0:return p,'cached',os.path.getsize(p)
 for attempt in range(8):
  try:
   r=requests.get(u,timeout=180); r.raise_for_status(); open(p,'wb').write(r.content); return p,'downloaded',len(r.content)
  except Exception as e: err=repr(e); time.sleep(2+attempt)
 return p,'FAILED '+err,0
with ThreadPoolExecutor(max_workers=2) as ex:
 for x in ex.map(get,urls): print('\t'.join(map(str,x)),flush=True)
