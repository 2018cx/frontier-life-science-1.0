import sys,requests,struct,zlib,time; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
from tabix_remote import TabixIndex
url='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90018001-GCST90019000/GCST90018961/harmonised/GCST90018961.h.tsv.gz'
idx=TabixIndex(open('/app/data/raw/gwas/GCST90018961.h.tsv.gz.tbi','rb').read(),verbose=True)
# File is GRCh38? metadata said GRCh38. Gene coords 41866908-41930551.
chrom='17'; s=41850000; e=41950000
ch=idx.chunks(chrom,s,e); print('chunks',len(ch),[(a>>16,b>>16) for a,b in ch[:10]])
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
  except Exception: pass
# Chunk virtual offsets are sometimes unsorted/nested; fetch a generous block span around them.
start=min(a>>16 for a,b in ch); end=max(b>>16 for a,b in ch)
co=start; pay=[]; blocks=0
while co<=end+2_000_000:
 bl,p=getblock(co);pay.append(p);blocks+=1;co+=len(bl)
 # stop once block's records clearly passed chromosome 17 window
 nums=[]
 for ln in p.splitlines()[-5:]:
  z=ln.decode(errors='replace').split('\t')
  if len(z)>=2 and z[0]=='17':
   try: nums.append(int(z[1]))
   except: pass
 if nums and min(nums)>e+100 and blocks>5: break
print('blocks',len(pay),'bytes',sum(map(len,pay)))
# Keep lines matching chromosome 17 pos region
allrows=[]; hdr=None; seen=set()
for l in b''.join(pay).splitlines():
 f=l.decode(errors='replace').split('\t')
 if f[0]=='chromosome': hdr=f; continue
 if len(f)>=12 and f[0]=='17':
  try:p=int(f[1])
  except:continue
  if s<=p<=e:
   key=tuple(f[:8]);
   if key in seen: continue
   seen.add(key); allrows.append(f)
print('rows',len(allrows),'hdr',hdr)
if hdr:
 print('header cols',hdr)
 open('/app/data/raw/gwas/GCST90018961_acly_region.tsv','w').write('\t'.join(hdr)+'\n'+'\n'.join('\t'.join(x) for x in allrows)+'\n')
 # report min p and target variant proximity
 try:
  best=sorted(allrows,key=lambda x:float(x[7]))[:10]
  for x in best: print(x[0],x[1],x[2],x[3],x[4],x[5],x[6],x[7],x[11] if len(x)>11 else '')
 except Exception as ex: print(ex)
