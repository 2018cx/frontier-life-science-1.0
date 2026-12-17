import os,requests,struct,zlib,gzip,io,csv,zipfile,json,concurrent.futures as cf
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
from urllib3.util.retry import Retry
sess=requests.Session();sess.mount('https://', requests.adapters.HTTPAdapter(max_retries=Retry(total=4,status_forcelist=[429,500,502,503,504],backoff_factor=1)))
C=set(json.load(open('pug6'))['IdentifierList']['CID']+[5212,135413523]);
def block(url,a,b):
 r=sess.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=80);r.raise_for_status();assert r.headers['Content-Range'].startswith(f'bytes {a}-{b}/');return r.content
def group(k):
 name=f'{k+1:07d}_{k+1000:07d}';url='https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/'+name+'.zip';r=sess.get(url,headers={'Range':'bytes=0-99'},timeout=30);size=int(r.headers['Content-Range'].split('/')[-1]);tail=block(url,size-180000,size-1);z=zipfile.ZipFile(io.BytesIO(tail));
 for aid in ([596] if k==0 else [1460,1463,1468]):
  zi=z.getinfo(name+'/'+str(aid)+'.csv.gz');a=size-180000+zi.header_offset;print('aid',aid,zi.compress_size,flush=True);dat=block(url,a,a+zi.compress_size+300);assert dat[:4]==b'PK\x03\x04';start=30+sum(struct.unpack_from('<HH',dat,26));comp=dat[start:start+zi.compress_size];buf=zlib.decompress(comp,-15) if zi.compress_type==8 else comp;assert zlib.crc32(buf)==zi.CRC
  f=csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=io.BytesIO(buf)),encoding='utf-8',errors='replace'));labels=next(f);print(aid,labels[:9],labels[-6:],flush=True);cnt=0;hits=[]
  with gzip.open(f'tables/aid{aid}.tsv.gz','wt') as out:
   w=csv.writer(out,delimiter='\t');idx=[i for i,v in enumerate(labels) if i<4 or i>=8 and ('um' in v.lower() or 'nm' in v.lower() or 'response' in v.lower() or 'activity at' in v.lower()) and '50' not in v.lower()[:5]];w.writerow([labels[i] for i in idx]);
   for row in f:
    if len(row)<4 or not row[0].isdigit():continue
    cnt+=1;w.writerow([row[i] for i in idx]);
    if row[2].isdigit() and int(row[2]) in C:hits.append([row[i] for i in idx])
  print(aid,'samples',cnt,'identity hits',hits,flush=True)
with cf.ThreadPoolExecutor(2) as pool:list(pool.map(group,[0,1000]))
