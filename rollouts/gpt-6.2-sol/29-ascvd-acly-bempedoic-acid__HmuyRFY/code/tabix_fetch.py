import concurrent.futures,gzip,struct,requests,os,io,sys
from functools import partial
B='https://storage.googleapis.com/finngen-public-data-r12/'
N='https://ftp.ncbi.nlm.nih.gov/1000genomes/ftp/release/20130502/'
U={'I9_CORATHER':(B+'summary_stats/release/finngen_R12_I9_CORATHER.gz','17',40_800_000,42_950_000),'I9_CHD':(B+'summary_stats/release/finngen_R12_I9_CHD.gz','17',40_800_000,42_950_000),'FIN_LDL':(B+'lab_values/summary_stats/finngen_R12_3001308.gz','17',40_800_000,42_950_000),'chr17':(N+'ALL.chr17.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz','17',39_000_000,41_100_000)}
def rngidx(raw,chrom,lo,hi):
 f=io.BytesIO(gzip.decompress(raw)); read=lambda fmt:struct.unpack('<'+fmt,f.read(struct.calcsize('<'+fmt)))
 assert f.read(4)==b'TBI\1'; n,fmt,cseq,cstart,cend,meta,skip,l=read('8i'); names=f.read(l).decode().strip('\0').split('\0'); assert len(names)==n
 bins={0};
 for shift,off in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:bins.update(range(off+((lo-1)>>shift),off+((hi-1)>>shift)+1))
 for ch in names:
  selected=[]
  for _ in range(read('i')[0]):
   ID,nc=read('Ii'); pairs=[read('QQ') for _ in range(nc)]
   if ID in bins:selected+=pairs
  ix=[read('Q')[0] for _ in range(read('i')[0])]
  if chrom==ch:
   start=ix[(lo-1)>>14]; end=next((i for i in ix[((hi-1)>>14)+1:] if i and i>start),max(z for _,z in selected))
   return start>>16,(end>>16)+65536
 raise Exception(names)
def getrng(u,start,end):
 for attempt in range(3):
  try:
   with requests.get(u,headers={'Range':f'bytes={start}-{end}'},timeout=15,stream=True) as r:
    print('range',u.split('/')[-1],start,end,r.status_code,r.headers.get('content-range'),flush=True)
    if r.status_code==206: return r.content
    if start==0 and r.ok:return r.raw.read(end+1)
    if r.status_code==200: return None
  except requests.RequestException:
   if attempt==2:raise

def ungzip_segment(raw):
 i=0
 while i+18<len(raw):
  if raw[i:i+3]!=b'\x1f\x8b\x08':raise ValueError((i,raw[i:i+20]))
  sz=struct.unpack_from('<H',raw,i+16)[0]+1
  if i+sz>len(raw):break
  yield gzip.decompress(raw[i:i+sz]);i+=sz

def one(item):
 k,(uri,chrom,lo,hi)=item
 try:
  p=f'data/raw/{k.removesuffix("_LDLR")}.tbi'
  if not os.path.exists(p):
   r=requests.get(uri+'.tbi',timeout=15);r.raise_for_status();open(p,'wb').write(r.content)
  start,end=rngidx(open(p,'rb').read(),chrom,lo,hi)
  raw=getrng(uri,start,end)
  if raw is None and 'storage.googleapis' in uri:
   from urllib.parse import quote
   raw=getrng(B.replace(B.split('/')[-2]+'/','')+'download/storage/v1/b/finngen-public-data-r12/o/'+quote(uri.removeprefix(B),safe='')+'?alt=media',start,end)
  if raw is None:raise IOError('no HTTP range support')
  header=getrng(uri,0,65535)
  if header is None:raise IOError('missing header')
  n=0
  with open(f'analysis/tables/{k}.tsv','wb') as out:
   head=b''.join(ungzip_segment(header)).splitlines()
   for row in head:
    if row.startswith(b'#') or row.startswith(b'chrom\t'):out.write(row+b'\n')
    else:break
   for row in b''.join(ungzip_segment(raw)).splitlines():
    fields=row.split(b'\t',2)
    if len(fields)==3 and fields[0]==chrom.encode() and fields[1].isdigit() and lo<=int(fields[1])<=hi:out.write(row+b'\n'); n+=1
  print(k,n,flush=True)
 except Exception as e:print(k,type(e).__name__,str(e),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(6) as ex:list(ex.map(one,U.items()))
