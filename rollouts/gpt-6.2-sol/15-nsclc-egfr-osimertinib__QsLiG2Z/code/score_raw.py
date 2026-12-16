import requests, pathlib, struct, re, concurrent.futures, zlib, gzip, sys, time
import pandas as pd
p=pathlib.Path('data/raw'); out=p/'sanger_counts';out.mkdir(exist_ok=True)
url='https://cmp.cog.sanger.ac.uk/download/Project_score_raw_counts.zip'
def byte_range(a,b):
 for host in [url,url,url]:
  try:
   rr=requests.get(host,params={'r':f'{a}-{b}'},headers={'Range':f'bytes={a}-{b}'},timeout=(10,55));rr.raise_for_status();assert rr.status_code==206 and rr.headers['Content-Range'].startswith(f'bytes {a}-{b}/'),(rr.status_code,rr.headers.get('Content-Range'));return rr.content
  except Exception as e: print(a,b,repr(e),flush=True);time.sleep(.2)
 raise RuntimeError((a,b))
if not (out/'central.bin').exists():
 d=(p/'sanger_raw.zip').read_bytes(); i=d.rfind(b'PK\x05\x06');_,_,_,_,_,n,start,_=struct.unpack_from('<4s4H2LH',d,i); (out/'central.bin').write_bytes(byte_range(start,start+n-1))
d=(out/'central.bin').read_bytes(); i=0; entries=[]
while i<len(d):
 h=struct.unpack_from('<4s6H3L5H2L',d,i); assert h[0]==b'PK\x01\x02'; a,b,c=h[10:13]; fn=d[i+46:i+46+a].decode(); i+=46+a+b+c; entries.append((fn,h[8],h[-1],h[4],h[7]))
norm=lambda x:re.sub('[^A-Z0-9]','',x.upper())
m=pd.read_csv(p/'Model.csv').query('DepmapModelType == "LUAD"'); lut=dict(zip(m.CellLineName.map(norm),m.ModelID)); lut['H1975']='ACH-000587'; lut['H1650']='ACH-000035';
def model(fn):return lut.get(norm(re.split('_',pathlib.Path(fn).name)[0]))
entries1=[e for e in entries if (model(e[0]) or re.search('library|plasmid|pdna|lib90|annotation|day0|replicate|sample|control',e[0],re.I)) and not e[0].endswith('/')];
for e in entries1:print(model(e[0]),*e,flush=True)
pd.DataFrame(entries1,columns=['file','compressed','start','method','crc']).assign(ModelID=[model(e[0]) for e in entries1]).to_csv(out/'index.tsv',sep='\t',index=False)
if len(sys.argv)==1:sys.exit()
def extract(e):
 fn,n,start,method,crc=e; dst=out/pathlib.Path(fn).name
 if dst.exists():return
 d=byte_range(start,start+n+512); h=struct.unpack_from('<4s5H3L2H',d,0); a,b=h[-2:]; assert h[0]==b'PK\x03\x04' and d[30:30+a].decode()==fn; data=d[30+a+b:30+a+b+n]; z=zlib.decompress(data,-15) if method==8 else data; assert zlib.crc32(z)==crc
 dst.write_bytes(z);print('EXTRACTED',model(fn),dst.name,len(z),flush=True)
with concurrent.futures.ThreadPoolExecutor(max_workers=22) as ex:list(ex.map(extract,[e for e in entries1 if model(e[0]) or re.search('plasmid|pdna|library|annotation|control',e[0],re.I)]))
