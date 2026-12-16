"""Extract small GRCh38 windows using official TBI indexes and HTTP ranges."""
import gzip,io,struct,requests
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D=Path('/app/data/raw')
CV='https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz'
GN='https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/vcf/exomes/gnomad.exomes.v4.1.sites.chr14.vcf.bgz'
def download(url,start=None,end=None):
 if start is not None:
  # Some shared HTTP caches key on URL alone.
  z=requests.get(url,params={'range_key':f'{start}-{end}'},headers={'Range':f'bytes={start}-{end}'},timeout=35,stream=True)
  assert z.status_code==206 and z.headers['Content-Range'].startswith(f'bytes {start}-{end}/'),(z.status_code,z.headers)
 else:
  z=requests.get(url,timeout=35);z.raise_for_status()
 return z.content
def extract(url, chrom, beg, end, out):
 idx_path=D/(url.rsplit('/',1)[1]+'.tbi')
 if not idx_path.exists(): idx_path.write_bytes(download(url+'.tbi'))
 b=io.BytesIO(gzip.decompress(idx_path.read_bytes()))
 def rd(fmt):return struct.unpack('<'+fmt,b.read(struct.calcsize('<'+fmt)))
 assert b.read(4)==b'TBI\1'
 n,fmt,sc,bc,ec,meta,skip,l_nm=rd('8i')
 names=b.read(l_nm).rstrip(b'\0').decode().split('\0')
 wanted={0}
 for off,shift in [(1,26),(9,23),(73,20),(585,17),(4681,14)]: wanted.update(range(off+(beg>>shift),off+((end-1)>>shift)+1))
 chunks=[]
 for c in names:
  n_bin,=rd('i')
  for _ in range(n_bin):
   bin_id,nc=rd('Ii'); pairs=[rd('QQ') for i in range(nc)]
   if c==chrom and bin_id in wanted:chunks+=pairs
  n_intv,=rd('i'); lin=rd(str(n_intv)+'Q')
  if c==chrom:
   low=lin[beg>>14];chunks=[(max(a,low),z) for a,z in chunks if z>low];break
 a=min(a for a,z in chunks);z=max(z for a,z in chunks);start=a>>16;stop=z>>16
 data=download(url,start,stop+65535)
 p=0; text=bytearray()
 while p+18<=len(data):
  assert data[p:p+2]==b'\x1f\x8b'; size=struct.unpack_from('<H',data,p+16)[0]+1
  if p+size>len(data) or start+p>stop:break
  block=gzip.decompress(data[p:p+size]); text.extend(block[(a&65535) if p==0 else 0:(z&65535) if start+p==stop else len(block)]); p+=size
 count=0
 with gzip.open(D/out,'wt') as f:
  for line in text.decode().splitlines():
   fields=line.split('\t',3)
   if len(fields)>=3 and fields[0]==chrom and beg<int(fields[1])<=end:
    f.write(line+'\n');count+=1
 print(out,'compressed bytes',len(data),'records',count,'range',chrom,beg+1,end,flush=True)
if __name__=='__main__':
 with ThreadPoolExecutor() as p:
  a=p.submit(extract,CV,'14',23412731,23436137,'clinvar_MYH7.tsv.gz'); b=p.submit(extract,GN,'chr14',23412731,23436137,'gnomad_MYH7.tsv.gz');a.result();b.result()
