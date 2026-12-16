import struct, gzip, requests, zlib, sys, io

def extract(url, idx, chrom, start, end):
 f=io.BytesIO(gzip.decompress(open(idx,'rb').read())); assert f.read(4)==b'TBI\1'
 def get(n=1,typ='i'):return struct.unpack('<'+str(n)+typ,f.read(n*struct.calcsize(typ)))
 n, fmt, seq,pos,stop,meta,skip,nameslen=get(8); names=f.read(nameslen).decode().rstrip('\x00').split('\x00'); assert chrom in names,names
 bins={0}; beg=start-1
 for shift,offset in [(26,1),(23,9),(20,73),(17,585),(14,4681)]: bins.update(range(offset+(beg>>shift),offset+((end-1)>>shift)+1))
 ranges=[]
 for name in names:
  for _ in range(get()[0]):
   bn, nseg=get(2)
   for i in range(nseg):
    a,b=get(2,'Q')
    if name==chrom and bn in bins:ranges.append((a,b))
  nlin,=get(); lind=get(nlin,'Q')
  if name==chrom:break
 minvo=lind[min(beg>>14,len(lind)-1)] if lind else 0
 ranges=sorted((max(a,minvo),b) for a,b in ranges if b>minvo)
 blocks=[]
 for a,b in ranges:
  if blocks and a>>16<=(blocks[-1][1]>>16)+65536:
   blocks[-1]=(blocks[-1][0],max(b,blocks[-1][1]))
  else:blocks.append((a,b))
 maxbyte=None
 s=requests.Session()
 def fetch(a,b):
  nonlocal maxbyte
  if maxbyte:b=min(b,maxbyte)
  r=s.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=35,stream=True)
  assert r.status_code==206,(r.status_code,url)
  cr=r.headers['Content-Range']; lo,hi=map(int,cr.split()[1].split('/')[0].split('-'));maxbyte=int(cr.split('/')[-1])-1
  assert lo==a and hi==min(b,maxbyte),cr
  return r.content
 z=zlib.decompressobj(31); first=fetch(0,65535); h=z.decompress(first).decode(errors='replace').splitlines()[0]
 if fmt==2:
  blob=fetch(0,262143); parts=[]
  while len(blob)>18:
   n=struct.unpack_from('<H',blob,16)[0]+1
   if n>len(blob):break
   parts.append(gzip.decompress(blob[:n])); blob=blob[n:]
   if b'\n#CHROM' in b''.join(parts) and b''.join(parts).split(b'\n#CHROM')[1].count(b'\n')>0:break
  h='#CHROM'+b''.join(parts).split(b'\n#CHROM')[1].split(b'\n')[0].decode()
 print(f'{chrom}:{start}-{end} blocks {blocks} fetched {url}',file=sys.stderr)
 yield h
 seen=set()
 for va,vb in blocks:
  low,high=va>>16,vb>>16; body=fetch(low,high+65535); ptr=0; chunks=[]
  while ptr+18<len(body):
   assert body[ptr:ptr+4]==b'\x1f\x8b\x08\x04'
   length=struct.unpack_from('<H',body,ptr+16)[0]+1
   if low+ptr>high:break
   d=gzip.decompress(body[ptr:ptr+length]); left=(va&65535) if ptr==0 else 0; right=(vb&65535) if low+ptr==high else len(d)
   chunks.append(d[left:right]);ptr+=length
  for row in b''.join(chunks).decode().splitlines():
   if row.startswith('#') or row==h: continue
   cols=row.split('\t',2)
   if len(cols)>=3 and cols[0]==chrom and start<=int(cols[1])<=end and row not in seen:
    seen.add(row); yield row
if __name__=='__main__':
 for row in extract(sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5])):print(row)
