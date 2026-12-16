import sys,base64,time,os
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
repo=sys.argv[1];path=sys.argv[2];out=sys.argv[3]
u='https://api.github.com/repos/'+repo+'/contents/'+path
for i in range(8):
 try:
  r=requests.get(u,timeout=120);print('contents',r.status_code,len(r.content))
  if r.status_code!=200: time.sleep(2);continue
  d=r.json();sha=d['sha'];print('sha',sha,'size',d.get('size'))
  b=requests.get('https://api.github.com/repos/'+repo+'/git/blobs/'+sha,timeout=120)
  print('blob',b.status_code,len(b.content))
  if b.status_code==200:
   x=b.json();data=base64.b64decode(x['content']);open(out,'wb').write(data);print('wrote',len(data));break
 except Exception as e:print('retry',e);time.sleep(2)
