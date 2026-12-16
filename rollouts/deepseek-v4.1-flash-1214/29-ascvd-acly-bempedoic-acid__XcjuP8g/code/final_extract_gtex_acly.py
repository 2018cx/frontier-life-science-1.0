import sys,requests,zlib,struct; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
from tabix_remote import TabixIndex
idx=TabixIndex(open('/app/data/raw/gtex_artery_coronary.tbi','rb').read()); chunks=idx.chunks('17',41866908,41930551); print('chunks',len(chunks),[(a>>16,b>>16) for a,b in chunks],flush=True)
url='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz'
def getblock(co):
 for i in range(10):
  try:
   r=requests.get(url,headers={'Range':f'bytes={co}-{co+65535}'},timeout=60); d=r.content
   xlen=struct.unpack_from('<H',d,10)[0];p=12;bs=None
   while p+4<=12+xlen:
    a,b,l=struct.unpack_from('<BBH',d,p)
    if (a,b)==(66,67) and l==2:bs=struct.unpack_from('<H',d,p+4)[0]+1;break
    p+=4+l
   if bs and len(d)>=bs:return d[:bs],zlib.decompress(d[:bs],16+zlib.MAX_WBITS)
  except Exception:pass
cs=chunks[0][0]>>16; ce=chunks[-1][1]>>16;co=cs; pay=[]
while co<=ce:
 bl,p=getblock(co);pay.append(p);co+=len(bl)
data=b''.join(pay); rows={}
for l in data.splitlines():
 f=l.decode(errors='replace').split('\t')
 if len(f)==18 and f[6]=='ENSG00000131473':
  pos=int(f[13])
  if 41866908<=pos<=41930551: rows[f[0]]=f
print('dedup rows',len(rows),'minp',min(float(x[2]) for x in rows.values()),'p<0.05',sum(float(x[2])<0.05 for x in rows.values()),flush=True)
vals=sorted(rows.values(),key=lambda z:float(z[2]))
for x in vals[:10]: print(x[0],x[2],x[7],x[8],x[9],x[10],x[17])
hdr=['variant','r2','pvalue','molecular_trait_object_id','molecular_trait_id','maf','gene_id','median_tpm','beta','se','an','ac','chromosome','position','ref','alt','type','rsid']
open('/app/data/raw/gtex_artery_coronary_acly.tsv','w').write('\t'.join(hdr)+'\n'+'\n'.join('\t'.join(x) for x in vals)+'\n')
