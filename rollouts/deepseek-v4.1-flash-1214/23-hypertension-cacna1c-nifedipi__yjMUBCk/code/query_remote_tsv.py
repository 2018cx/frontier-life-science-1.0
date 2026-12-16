import sys,os,requests,json
sys.path.insert(0,os.path.dirname(__file__));import dns_resolve
url=sys.argv[1];targets=[(12,2184560),(12,2438810)]
h=requests.head(url,timeout=30);size=int(h.headers['Content-Length'])
def get(a,b):return requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=30).content
def at(off):
 d=get(off,min(size-1,off+30000));nl=d.find(b'\n')
 if nl<0:return (999,10**12,None)
 line=d[nl+1:d.find(b'\n',nl+1)];p=line.split(b'\t')
 try:return (int(p[0]),int(p[1]),line.decode())
 except:return (999,10**12,None)
lines={}; header=get(0,3000).split(b'\n')[0].decode()
for t in targets:
 lo,hi=0,size
 while lo<hi:
  mid=(lo+hi)//2;cur=at(mid)
  if (cur[0],cur[1]) < t:lo=mid+1
  else:hi=mid
 a=max(0,lo-100000);b=min(size-1,lo+100000);d=get(a,b)
 for line in d.decode(errors='replace').splitlines():
  p=line.split('\t')
  try:
   if (int(p[0]),int(p[1])) in targets:lines[line]=p
  except:pass
out=[]
for line,p in lines.items():out.append(dict(zip(header.split('\t'),p)))
open('/app/analysis/results/height_instrument_rows.json','w').write(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
