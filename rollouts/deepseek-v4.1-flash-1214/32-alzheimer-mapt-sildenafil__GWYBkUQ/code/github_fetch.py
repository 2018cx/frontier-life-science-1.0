import sys,requests,os
sys.path.insert(0,'/app/analysis');import netpatch
if len(sys.argv)<3: raise SystemExit('usage: github_fetch.py URL OUT')
u,out=sys.argv[1:3]; r=requests.get(u,timeout=180); print(r.status_code,len(r.content),r.headers.get('content-type')); r.raise_for_status();open(out,'wb').write(r.content)
