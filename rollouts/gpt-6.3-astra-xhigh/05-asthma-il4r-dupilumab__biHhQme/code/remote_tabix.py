# minimal tabix TBI regional fetch for HTTP servers that support Range but not htslib transport
import struct,gzip,zlib,requests,sys,subprocess,tempfile,os
idx_path=sys.argv[1];url=sys.argv[2];chrom=sys.argv[3];start=int(sys.argv[4]);end=int(sys.argv[5])
buf=gzip.open(idx_path,'rb').read();i=0
def i32():
 global i;x=struct.unpack_from('<i',buf,i)[0];i+=4;return x
def u32():
 global i;x=struct.unpack_from('<I',buf,i)[0];i+=4;return x
def u64():
 global i;x=struct.unpack_from('<Q',buf,i)[0];i+=8;return x
assert buf[:4]==b'TBI\x01';i=4
n_ref=i32();fmt=i32();col_seq=i32();col_beg=i32();col_end=i32();meta=i32();skip=i32();l_nm=i32();names=buf[i:i+l_nm].decode().rstrip('\0').split('\0');i+=l_nm
print('header',n_ref,fmt,col_seq,col_beg,col_end,meta,skip,'contigs',len(names))
refs=[]
for rid in range(n_ref):
 n_bin=i32();bins={}
 for _ in range(n_bin):
  b=u32();n_chunk=i32();bins[b]=[(u64(),u64()) for _ in range(n_chunk)]
 n_intv=i32();linear=[u64() for _ in range(n_intv)];refs.append((bins,linear))
ri=names.index(chrom);beg=start-1;fin=end
# Tabix (TBI) bin hierarchy, [beg, end)
bins=[0]
for shift,off in [(26,1),(23,9),(20,73),(17,585),(14,4681)]:
 bins.extend(range(off+(beg>>shift),off+((fin-1)>>shift)+1))
mp=beg>>14;li=refs[ri][1];minoff=li[mp] if mp<len(li) else 0
chunks=[]
for b in bins:
 for lo,hi in refs[ri][0].get(b,[]):
  if hi>minoff:chunks.append((max(lo,minoff),hi))
chunks.sort();merged=[]
for lo,hi in chunks:
 if merged and lo<=merged[-1][1]:merged[-1]=(merged[-1][0],max(hi,merged[-1][1]))
 else:merged.append((lo,hi))
print('query',chrom,start,end,'bins',len(bins),'chunks',len(merged),'ranges',[(a>>16,b>>16) for a,b in merged])
lines=set();total=0
for virtual_lo,virtual_hi in merged:
 off=virtual_lo>>16; endblock=virtual_hi>>16; ustart=virtual_lo&65535; uend=virtual_hi&65535
 if virtual_hi==virtual_lo:continue
 if uend==0:lastblock=endblock
 else:lastblock=endblock
 # Fetch complete BGZF members covering this virtual-offset chunk (range access only).
 tmp='/tmp/tbi-range-'+str(os.getpid())+'.bin';endfetch=lastblock+65535
 cmd=['curl','-sSL','--fail','--retry','3','--retry-all-errors','--max-time','60','--range',f'{off}-{endfetch}','-o',tmp,url]
 q=subprocess.run(cmd,capture_output=True,text=True)
 if q.returncode:raise RuntimeError(('curl failed',q.stderr))
 raw=open(tmp,'rb').read()
 blocks=[];pos=0;abspos=off
 while abspos<=lastblock:
  if len(raw)-pos<18:raise RuntimeError(('short block header',abspos,len(raw)-pos))
  n=struct.unpack_from('<H',raw,pos+16)[0]+1
  if n<26 or len(raw)-pos<n:raise RuntimeError(('short BGZF member',abspos,n,len(raw)-pos))
  member=raw[pos:pos+n];dat=zlib.decompress(member,31);current=abspos;blocks.append((current,dat));pos+=n;abspos+=n
  if current==lastblock:break
  if current>lastblock:raise RuntimeError(('index offset not block boundary',current,lastblock))
 # If lastblock was not exactly on a member boundary (normally it is), walk to containing member.
 if not blocks or blocks[-1][0]!=lastblock:raise RuntimeError(('end BGZF block not found',lastblock,[x[0] for x in blocks[-2:]]))
 start_i=next((k for k,x in enumerate(blocks) if x[0]==off),None)
 end_i=next((k for k,x in enumerate(blocks) if x[0]==lastblock),None)
 selected=b''.join(x[1] for x in blocks[start_i:end_i+1]);endrel=sum(len(x[1]) for x in blocks[start_i:end_i])+uend
 piece=selected[ustart:endrel];total+=len(piece)
 for line in piece.splitlines():
  try:
   f=line.decode().split('\t');p=int(f[2])
   if f[1]==chrom and start<=p<=end:lines.add(line.decode())
  except Exception:pass
print('decompressed bytes',total,'rows',len(lines))
for line in sorted(lines,key=lambda x:int(x.split('\t')[2])):print(line)
