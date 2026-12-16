import sys,os,requests,time;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
url,out=sys.argv[1:3];os.makedirs(os.path.dirname(out),exist_ok=True)
r=requests.head(url,timeout=30);total=int(r.headers['content-length'])
while not os.path.exists(out) or os.path.getsize(out)<total:
 pos=os.path.getsize(out) if os.path.exists(out) else 0
 try:
  with requests.get(url,headers={'Range':f'bytes={pos}-{min(pos+32767,total-1)}'},stream=True,timeout=20) as r:
   r.raise_for_status()
   with open(out,'ab') as f:
    for c in r.iter_content(32768):
     if c:f.write(c)
 except Exception as e: print('retry',pos,repr(e),flush=True);time.sleep(.3)
 print(os.path.getsize(out),total,flush=True)
