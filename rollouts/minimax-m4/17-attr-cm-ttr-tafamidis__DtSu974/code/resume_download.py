import sys,requests,os,time,re
sys.path.insert(0,'/app/analysis');import netdns;netdns.enable()
url=sys.argv[1];out=sys.argv[2]
s=requests.Session();s.headers.update({'User-Agent':'Mozilla/5.0'})
# probe range
r=s.get(url,headers={'Range':'bytes=0-0'},timeout=120,stream=True); cr=r.headers.get('content-range',''); print('probe',r.status_code,cr,flush=True)
m=re.search(r'/(\d+)$',cr); size=int(m.group(1)) if m else 0
data=b''
if not size:
 data=r.content;size=len(data);print('no range, got',size)
pos=os.path.getsize(out) if os.path.exists(out) else 0
if pos==0 and data:
 open(out,'wb').write(data);pos=len(data)
while pos<size:
 try:
  r=s.get(url,headers={'Range':f'bytes={pos}-{min(pos+1*1024*1024-1,size-1)}'},timeout=300,stream=True)
  if r.status_code not in (200,206): print('status',r.status_code,r.text[:200],flush=True);time.sleep(10);continue
  with open(out,'ab') as f:
   for chunk in r.iter_content(1024*1024):
    if chunk: f.write(chunk);pos+=len(chunk)
  print('pos',pos,'/',size,flush=True)
 except Exception as e: print('err',repr(e),flush=True);time.sleep(10)
print('done',os.path.getsize(out))
