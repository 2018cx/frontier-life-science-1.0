import sys,requests,os
sys.path.insert(0,'/app/analysis');import net;net.install()
u,out=sys.argv[1:3]
with requests.get(u,stream=True,timeout=(20,120)) as r:
 r.raise_for_status()
 with open(out+'.part','wb') as f:
  for ch in r.iter_content(1024*1024):f.write(ch)
os.rename(out+'.part',out);print(out,os.path.getsize(out))
