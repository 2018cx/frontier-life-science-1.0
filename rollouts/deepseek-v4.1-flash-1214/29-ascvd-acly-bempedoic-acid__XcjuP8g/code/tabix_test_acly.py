import sys,requests,zlib,struct,math; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Correct remote Tabix reader: only retrieve exact BGZF blocks specified in chunks. Need establish that offsets are virtual (co<<16), and block start co is compressed.
# We already have index in /app/data/raw/gtex_artery_coronary.tbi. Fetch opened chunks and decompress each block exactly, then only lines whose byte virtual offset in each chunk.
idxp='/app/data/raw/gtex_artery_coronary.tbi'; url='https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/imported/GTEx_V8/ge/Artery_Coronary.tsv.gz'
# read index
sys.path.insert(0,'/app/analysis'); from tabix_remote import TabixIndex
idx=TabixIndex(open(idxp,'rb').read()); chunks=idx.chunks('17',41866908,41930551)
def getblock(co,tries=10):
 for i in range(tries):
  try:
   r=requests.get(url,headers={'Range':f'bytes={co}-{co+65535}'},timeout=60); d=r.content
   if d[:2]!=b'\x1f\x8b':raise ValueError('notgzip')
   xlen=struct.unpack_from('<H',d,10)[0]; p=12; bs=None
   while p+4<=12+xlen:
    a,b,l=struct.unpack_from('<BBH',d,p)
    if (a,b)==(66,67) and l==2: bs=struct.unpack_from('<H',d,p+4)[0]+1;break
    p+=4+l
   if not bs or len(d)<bs: raise ValueError(f'len {len(d)} {bs}')
   return d[:bs],zlib.decompress(d[:bs],16+zlib.MAX_WBITS)
  except Exception as e:
   if i==tries-1:raise
# traverse block chain only for starts
start=chunks[0][0]>>16; end=chunks[-1][1]>>16
co=start; lines=[]; voff=0; offsetmap=[]
while co<=end:
 blk,payload=getblock(co); offsetmap.append(((co<<16),voff,payload)); lines.append(payload); voff+=len(payload); co+=len(blk)
print('chunks',chunks,'blocks',len(lines))
full=b''.join(lines); # now correct carry handling
# filter records by genomic coord
rows=[]
for l in full.splitlines():
 f=l.decode(errors='replace').split('\t')
 if len(f)==18 and f[6]=='ENSG00000131473':
  rows.append(f)
print('acly rows',len(rows)); print(rows[:2])
