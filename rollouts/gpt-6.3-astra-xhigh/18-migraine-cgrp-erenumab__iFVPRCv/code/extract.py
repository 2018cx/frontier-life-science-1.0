from pathlib import Path
import requests,gzip,struct,json,concurrent.futures as cf,zlib,sys,io
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry
root=Path(__file__).resolve().parent
base='https://storage.googleapis.com/finngen-public-data-r12/'
meta=base+'meta_analysis/mvp_ukbb/summary_stats/G6_MIGRAINE_meta_out.tsv.gz'
genes={g['display_name']:(g['seq_region_name'],g['start'],g['end']) for g in json.load(open(root/'genes.json'))}

def get(u,r=None):
 s=requests.Session();s.mount('https://',HTTPAdapter(max_retries=Retry(total=4,backoff_factor=1,status_forcelist=[429,500,502,503,504])));h={'Range':f'bytes={r[0]}-{r[1]}'} if r else {};x=s.get(u,headers=h,timeout=70);x.raise_for_status()
 if r: assert x.status_code==206
 return x.content

def idx(u):
 f=root/(u.split('/')[-1]+'.tbi');
 if not f.exists():f.write_bytes(get(u+'.tbi'))
 g=gzip.open(f);assert g.read(4)==b'TBI\x01'
 def integers(n=1,t='i'):return struct.unpack('<'+str(n)+t,g.read(n*struct.calcsize(t)))
 n,*_,k=integers(8); names=g.read(k).decode().rstrip('\0').split('\0');out={}
 for name in names:
  for _ in range(integers()[0]):
   b,c=integers(2);g.read(16*c)
  out[name]=[i>>16 for i in integers(integers()[0],'Q')]
 return out

def bgzf(b):
 # tolerate trailing partial BGZF block; process complete blocks only
 i=0;data=[]
 while i+18<=len(b):
  n=struct.unpack('<H',b[i+16:i+18])[0]+1
  if i+n>len(b):break
  data.append(zlib.decompress(b[i:i+n],31));i+=n
 return b''.join(data).decode()

def run(n,u,margin=1000000,targets=['CALCA','CALCRL','RAMP1']):
 ix=idx(u);header=bgzf(get(u,(0,131071))).splitlines()[0];print(n,header[:110],list(ix)[:2],flush=True)
 def one(g):
  f=root/(n+'_'+g+'.tsv.gz');
  if f.exists():return
  c,a,b=genes[g];a-=margin;b+=margin;chrom=c if c in ix else 'chr'+c;l=ix[chrom];start=l[(a>>14)-3];end=l[(b>>14)+4]+131072
  x=bgzf(get(u,(start,end))).splitlines()[1:];x=[r for r in x if r.startswith(chrom+'\t') and a<=int(r.split('\t',2)[1])<=b]; print(g,len(x),x[0][:45],x[-1][:45],flush=True);assert int(x[0].split('\t')[1])<a+50000 and int(x[-1].split('\t')[1])>b-50000
  with gzip.open(f,'wt') as w:w.write('\n'.join([header]+x)+'\n')
 with cf.ThreadPoolExecutor(4) as pool:list(pool.map(one,targets))
if __name__=='__main__':
 run('multi',meta)
 for n,ss in [('MA','G6_MIGRAINE_WITH_AURA'),('MO','G6_MIGRAINE_NO_AURA')]:run(n,base+'summary_stats/release/finngen_R12_'+ss+'.gz',400000)
