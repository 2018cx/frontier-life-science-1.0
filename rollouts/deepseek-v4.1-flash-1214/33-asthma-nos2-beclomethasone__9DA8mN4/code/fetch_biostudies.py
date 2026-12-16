import sys;sys.path.insert(0,'/app/analysis');import net
import requests,json,os,time
accs=['E-GEOD-67472','E-GEOD-43696','E-GEOD-63142','E-GEOD-23611']
net._magic['www.ebi.ac.uk']='193.62.192.80'; net._magic['ftp.ebi.ac.uk']='193.62.193.165'; base='https://www.ebi.ac.uk/biostudies/files/{acc}/{fn}'
for acc in accs:
 p='/app/analysis/data/'+acc+'.json'
 if os.path.exists(p): x=json.load(open(p))
 else:
  r=requests.get('https://www.ebi.ac.uk/biostudies/api/v1/studies/'+acc,timeout=40);x=r.json();json.dump(x,open(p,'w'))
 files=[]
 def walk(o):
  if isinstance(o,dict):
   if o.get('type')=='file' and 'path' in o and o.get('attributes',[{}])[0].get('value')=='Processed Data': files.append(o)
   for v in o.values():
    if isinstance(v,(dict,list)):walk(v)
  elif isinstance(o,list):
   for v in o:walk(v)
 walk(x)
 print(acc,len(files),flush=True)
 for f in files:
  p='/app/analysis/data/'+acc+'/'+f['path'];os.makedirs(os.path.dirname(p),exist_ok=True)
  if os.path.exists(p) and os.path.getsize(p)==f['size']:continue
  u=base.format(acc=acc,fn=f['path'])
  for attempt in range(3):
   try:
    r=requests.get(u,timeout=40)
    if r.status_code==200 and len(r.content)==f['size']:
     open(p,'wb').write(r.content);break
    print('retry',f['path'],r.status_code,len(r.content),f['size'],flush=True)
   except Exception as e:print('err',f['path'],repr(e),flush=True)
 print('done',acc,flush=True)
