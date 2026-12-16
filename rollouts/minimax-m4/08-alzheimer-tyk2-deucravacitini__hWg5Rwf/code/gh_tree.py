import sys,time
sys.path.insert(0,'/app/analysis');import net;net.install();import requests
repo=sys.argv[1]
r=requests.get('https://api.github.com/repos/'+repo+'/git/trees/HEAD?recursive=1',timeout=60)
print(r.status_code,len(r.content),r.text[:200])
if r.status_code==200:
 for x in r.json().get('tree',[]): print(x['path'],x.get('size',''))
