import sys,base64,time,os
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
repo=sys.argv[1];path=sys.argv[2];out=sys.argv[3] if len(sys.argv)>3 else None
u='https://api.github.com/repos/'+repo+'/contents/'+path
for i in range(8):
 try:
  r=requests.get(u,timeout=120)
  print(r.status_code,len(r.content),r.url)
  if r.status_code==200:
   d=r.json();
   if d.get('encoding')=='base64': b=base64.b64decode(d['content'])
   else: b=r.content
   if out:open(out,'wb').write(b)
   print('bytes',len(b));break
 except Exception as e:print('retry',e);time.sleep(2)
