from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import requests,struct,zlib,zipfile,os
D=Path('/app/data/raw/pride');D.mkdir(exist_ok=True,parents=True)
base='pride/data/archive/2025/12/PXD028138/PRMT5_Data_01_-_Proteome_Discoverer_Output.xlsx'; total=10915128
hosts=['http://ftp.pride.ebi.ac.uk/','http://ftp.ebi.ac.uk/']
def req(z):
 start,end=z;p=D/f'{start}-{end}';
 if p.exists() and p.stat().st_size==end-start:return p.read_bytes()
 for it in range(8):
  try:
   r=requests.get(hosts[it%2]+base,params={'part':start} if it>=2 else None,headers={'Range':f'bytes={start}-{end-1}'},timeout=(5,15));assert r.status_code==206 and len(r.content)==end-start and r.headers['Content-Range']==f'bytes {start}-{end-1}/{total}';p.write_bytes(r.content);return r.content
  except Exception as ex: err=str(ex)
 print('FAILED',start,end,err,flush=True);raise IOError((start,end))
tail=req((10900000,total)); fpath=D/'sparse.xlsx';
with fpath.open('wb') as f:f.seek(10900000);f.write(tail)
with zipfile.ZipFile(fpath) as z: ents={x.filename:x for x in z.infolist()}
def entry(path):
 x=ents[path]; off=x.header_offset; sz=x.compress_size; cap=min(off+sz+1024,total); step=64<<10
 parts=[(i,min(i+step,cap)) for i in range(off,cap,step)];
 with ThreadPoolExecutor(10) as e:b=b''.join(e.map(req,parts))
 fname,extra=struct.unpack_from('<HH',b,26); o=30+fname+extra; out=zlib.decompress(b[o:o+sz],-15); assert len(out)==x.file_size and zlib.crc32(out)==x.CRC; (D/path.rsplit('/',1)[-1]).write_bytes(out);print(path,len(out),flush=True)
import sys
names=sys.argv[1:] or ['xl/workbook.xml','xl/_rels/workbook.xml.rels','xl/sharedStrings.xml',*[f'xl/worksheets/sheet{i}.xml' for i in [2,3,4,5,6,7]]]
with ThreadPoolExecutor(4) as e:list(e.map(entry,names))
