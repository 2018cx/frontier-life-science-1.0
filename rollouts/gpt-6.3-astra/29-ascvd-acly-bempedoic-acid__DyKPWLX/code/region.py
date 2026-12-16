from more import *
import struct,gzip,zlib,time
ref='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/'
files={k:v+v.split('/')[-3]+'.h.tsv.gz' for k,v in urls.items()}
files['R']=ref+'ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
def fetch(u,range_=None):
 for i in range(9):
  try:
   r=requests.get(u,headers={'Range':'bytes='+range_} if range_ else {},timeout=40,stream=True);assert r.status_code==(206 if range_ else 200),r.status_code;return r.content
  except Exception as e:print(u[-27:],e,flush=True);time.sleep(1)
 raise ValueError(u)
def dec(d):
 out=[]
 while len(d)>18:
  size=int.from_bytes(d[16:18],'little')+1
  if size>len(d):break
  out.append(gzip.decompress(d[:size]));d=d[size:]
 return b''.join(out)
def data(k):
 u=files[k];name=k+'.tbi'
 if not os.path.exists(name):open(name,'wb').write(fetch(u+'.tbi'))
 f=gzip.open(name);print(k,f.read(4));a=struct.unpack('<8i',f.read(32));names=f.read(a[-1]).decode().strip('\0').split('\x00');print(k,names[:24]);I=lambda:struct.unpack('<i',f.read(4))[0]
 for chrom in names:
  for _ in range(I()):f.read(4);f.read(16*I())
  n=I();idx=struct.unpack('<%dQ'%n,f.read(8*n))
  if chrom in ['17','chr17']:
   start=idx[(39700000 if k=="R" else 41600000)>>14]>>16;end=idx[(40400000 if k=="R" else 42200000)>>14]>>16;print(k,start,end,flush=True);break
 head=dec(fetch(u,'0-262143'));print(k,head[:270],flush=True);open(k+'.header','wb').write(head)
 body=dec(fetch(u,f'{start}-{end+100000}'));open(k+'.region','wb').write(body);print(k,body[:150],body[-150:],flush=True)
files["E"]=next(l.split("\t")[9].replace("ftp:","https:") for l in open("paths") if "QTD000266" in l)
if __name__=='__main__':
 open('panel','wb').write(fetch(ref+'integrated_call_samples_v3.20130502.ALL.panel'))
 for k in files:
  try:data(k)
  except Exception as e:print(k,e)
