#!/usr/bin/env python3
import gzip,struct,subprocess,sys,os,io,zlib,socket,random
sys.path.insert(0,'/app/analysis');import dnsfix
ip=dnsfix._query('ftp.ebi.ac.uk')[0]
base='http://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90654001-GCST90655000/'
items=[('GCST90654628','GCST90654628.h.tsv.gz'),('GCST90654629','GCST90654629.h.tsv.gz'),('GCST90654630','GCST90654630.h.tsv.gz')]
def parse_tbi(tbi):
 b=gzip.decompress(tbi);off=36;l=struct.unpack('<I',b[32:36])[0];off+=l;refs={}
 # names starts at 36 but l includes all names
 names=b[36:36+l].split(b'\0')
 sizestruct=struct.unpack('<IIIII',b[8:28])[0]
 for ref in range(sizestruct):
  nb=struct.unpack('<I',b[off:off+4])[0];off+=4;chunks=[]
  for _ in range(nb):
   bid,nc=struct.unpack('<II',b[off:off+8]);off+=8
   for k in range(nc):chunks.append(struct.unpack('<QQ',b[off:off+16]));off+=16
  ni=struct.unpack('<I',b[off:off+4])[0];off+=4+8*ni;refs[(ref+1)]=chunks
 return refs
def curlrange(url,st,en,out):
 subprocess.run(['curl','-sS','--fail','--retry','5','--connect-timeout','10','--max-time','180','--resolve',f'ftp.ebi.ac.uk:80:{ip}','-r',f'{st}-{en}',url,'-o',out],check=True)
def extract(path,out):
 # path BGZF file; gzip.decompress handles concatenated BGZF members
 raw=gzip.decompress(open(path,'rb').read())
 with open(out,'wb') as f:
  for line in raw.splitlines(keepends=True):
   p=line.split(b'\t',3)
   if len(p)>=3 and p[0] in (b'16',b'chr16'):
    try:
     pos=int(p[1])
     if 31000000<=pos<=32000000:f.write(line)
    except:pass
 print('extracted',path,sum(1 for _ in open(out,'rb')))
os.makedirs('/app/data/raw/gwas_slices',exist_ok=True)
for acc,fn in items:
 url=base+acc+'/harmonised/'+fn;tbiurl=url+'.tbi'
 subprocess.run(['curl','-sS','--fail','--retry','5','--connect-timeout','10','--max-time','120','--resolve',f'ftp.ebi.ac.uk:80:{ip}',tbiurl,'-o',f'/tmp/{acc}.tbi'],check=True)
 chunks=parse_tbi(open(f'/tmp/{acc}.tbi','rb').read())[16];st=(min(x[0] for x in chunks)>>16)&~65535;en=((max(x[1] for x in chunks)>>16)+65536)
 # align-ish just take exact from st; BGZF begins there
 print(acc,'range',st,en,en-st,flush=True)
 rawp=f'/tmp/{acc}.bgz';curlrange(url,st,en,rawp)
 try:extract(rawp,f'/app/data/raw/gwas_slices/{acc}_chr16_31-32Mb.tsv')
 except Exception as e:print('EXTRACT ERR',acc,e)
