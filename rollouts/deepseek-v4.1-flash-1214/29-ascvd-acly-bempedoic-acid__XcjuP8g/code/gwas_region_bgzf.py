import sys,requests,zlib,time,struct,json,re; sys.path.insert(0,'/app/analysis'); import netutil; netutil.install()
# Fetch only a genomic region from sorted, BGZF-compressed GWAS files using binary search over BGZF blocks.
class RemoteGzipBGZF:
 def __init__(self,u): self.u=u
 def block(self,off):
  for i in range(8):
   try:
    r=requests.get(self.u,headers={'Range':f'bytes={off}-{off+131071}'},timeout=60); data=r.content
    if data[:2]!=b'\x1f\x8b': raise RuntimeError('bad gzip')
    xlen=struct.unpack_from('<H',data,10)[0]; p=12; bsize=None
    while p+4<=12+xlen:
     si1,si2,slen=struct.unpack_from('<BBH',data,p)
     if (si1,si2)==(66,67) and slen==2: bsize=struct.unpack_from('<H',data,p+4)[0]+1; break
     p+=4+slen
    if not bsize or len(data)<bsize: raise RuntimeError('incomplete block')
    return bsize,zlib.decompress(data[:bsize],16+zlib.MAX_WBITS)
   except Exception as e:
    if i==7: raise
    time.sleep(1.5)
def read_lines(u,k,stop_after=None):
 """Find kth byte range via brute block stepping? We only need sorted chromosome=17 region; binary search not possible on compressed block without offsets.
 Use sequential block fetch from first chromosome 17 block by binary search in uncompressed coordinate: requires random block access impossible without index.
 Instead scan block contents via a coarse remote estimate? We can binary search compressed blocks by decompressing sampled blocks and reading chromosome field.
 """
 g=RemoteGzipBGZF(u)
 # estimate total compressed size from HEAD
 r=requests.head(u,timeout=30); total=int(r.headers.get('content-length',0)); lo=0; hi=total-1
 # Find first block whose first record chromosome >= target by binary search over compressed offset assuming ~uniform compression.
 def chrom_at(off):
  bs,p=g.block(off); return p.split(b'\n',1)[0]
 # binary search adjacent blocks (any offset works only at block starts! increment until starts valid isn't known)
 # Use offsets discovered by stepping from estimate, CORRECT by scanning within a 1MB window for BGZF headers
 lo=0; hi=total-1
 # Find block near estimated 17/22 fraction using estimate 17/22, then step blocks linearly
 pos=0; ratio=17/22
 guess=int(total*ratio); guess=max(0,guess-2_000_000)
 # advance from guess aligned by scanning gzip headers in window
 data=requests.get(u,headers={'Range':f'bytes={guess}-{guess+4_000_000}'},timeout=120).content
 starts=[]; i=0
 while True:
  j=data.find(b'\x1f\x8b\x08\x04',i)
  if j<0: break
  starts.append(guess+j); i=j+1
 # decode starts and see chromosome values
 found=None
 for st in starts:
  try: bs,p=g.block(st); first=p.split(b'\n',1)[0].decode(errors='replace')
  except: continue
  c=first.split('\t')[0]
  if c=='17': found=st; break
  if c.isdigit() and int(c)>17: break
 if found is None:
  # fallback binary search approximate not possible; raise
  raise RuntimeError('chr17 block not found')
 # get handful blocks around found
 bs,p=g.block(found); return p
if __name__=='__main__':
 u=sys.argv[1]
 for i in range(3):
  try: print(read_lines(u,0)[:300]); break
  except Exception as e: print(type(e).__name__,e)
