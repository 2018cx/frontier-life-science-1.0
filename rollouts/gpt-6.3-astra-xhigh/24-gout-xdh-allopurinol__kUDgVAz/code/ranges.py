from fetch_gen import u,names,raw
from pyliftover import LiftOver
import gzip,struct,requests,json,zlib,concurrent.futures

def tbi(path):
 f=gzip.open(path,'rb'); assert f.read(4)==b'TBI\1'
 def ints(n=1):return struct.unpack('<'+'i'*n,f.read(4*n))
 a=ints(8); cs=f.read(a[-1]).decode().strip('\x00').split('\x00');out={}
 for c in cs:
  for i in range(ints()[0]):
   b,n=ints(2); f.read(16*n)
  n=ints()[0];out[c]=[k>>16 for k in struct.unpack('<'+'Q'*n,f.read(8*n))]
 return out

def block(k,s,e):
 for i in range(3):
  r=requests.get(u[k],headers={'Range':f'bytes={s}-{e}'},timeout=45)
  if r.status_code==206 and r.headers['Content-Range'].startswith(f'bytes {s}-{e}/'):break
 else:raise RuntimeError((k,s,e,r.status_code,r.headers))
 b=r.content; txt=b''
 while len(b)>18:
  z=struct.unpack('<H',b[16:18])[0]+1
  if z>len(b):break
  txt+=gzip.decompress(b[:z]);b=b[z:]
 return txt.decode().splitlines()
if __name__=='__main__':
 lift=LiftOver(str(raw/'hg19ToHg38.over.chain.gz'))
 idx={k:tbi(raw/(k+'.tbi')) for k in u}
 header={k:block(k,0,65535)[0] for k in u};print(header,flush=True)
 def region(pair):
  k,g=pair;p=raw/(k+'_'+g+'.tsv.gz');j=json.load(open(raw/(g+'.json')));ch=j['seq_region_name'];s=j['start']-50000;e=j['end']+50000
  if k=='gout':
   s,e=[lift.convert_coordinate('chr'+ch,x-1)[0][1]+1 for x in [s,e]];s,e=sorted([s,e]);s-=30000;e+=30000
  if p.exists(): return g,k,'cached'
  idxs=idx[k][ch];lo=idxs[(s>>14)-1];hi=idxs[(e>>14)+2]+131072
  v=block(k,lo,hi);rows=[x for x in v if x.split('\t')[0]==ch and s<=int(x.split('\t')[1])<=e]; assert rows,(k,ch,v[0]);
  with gzip.open(p,'wt') as f:f.write('\n'.join([header[k]]+rows)+'\n')
  return g,k,ch,s,e,len(rows),rows[0][:45],rows[-1][:45],lo,hi
 with concurrent.futures.ThreadPoolExecutor(6) as pool:
  for r in pool.map(region,[(k,g) for g in names for k in u]):print(*r,flush=True)
