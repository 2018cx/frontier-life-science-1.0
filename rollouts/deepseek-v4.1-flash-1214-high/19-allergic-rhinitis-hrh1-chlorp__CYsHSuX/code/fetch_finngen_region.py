import gzip,struct,requests,zlib
TBI='/app/analysis/data/finngen_R12_ALLERG_RHINITIS.gz.tbi'
URL='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_ALLERG_RHINITIS.gz'
b=gzip.open(TBI,'rb').read();o=4
n_ref=struct.unpack_from('<i',b,o)[0];o+=4
fmt,cs,cb,ce,meta,skip,l_nm=struct.unpack_from('<7i',b,o);o+=28
names=b[o:o+l_nm].split(b'\0')[:n_ref];o+=l_nm
refs={}
for ri in range(n_ref):
 n_bin=struct.unpack_from('<i',b,o)[0];o+=4; bins={}
 for _ in range(n_bin):
  bid,nch=struct.unpack_from('<Ii',b,o);o+=8
  chunks=[struct.unpack_from('<QQ',b,o+j*16) for j in range(nch)];o+=nch*16;bins[bid]=chunks
 n_intv=struct.unpack_from('<i',b,o)[0];o+=4;o+=n_intv*8
 refs[names[ri]]=bins
chrom=b'3'; beg0,end0=11000000,11400000 # 0-based half-open; HRH1 span expanded
bins,d=set(),0
# standard BAI/TBI reg2bins (16-kb leaves, 8-level hierarchy)
for level_beg,level_end,shift,offset in [(0,0,26,1),(0,0,23,9),(0,0,20,73),(0,0,17,585),(0,0,14,4681)]:
 for k in range(offset+(beg0>>shift), offset+((end0-1)>>shift)+1): bins.add(k)
bins.add(0)
chunks=[]
for bid in bins:
 chunks += refs[chrom].get(bid,[])
chunks=sorted(set(chunks))
print('bins queried',len(bins),'chunks',len(chunks),'minmax blocks',chunks[0][0]>>16,chunks[-1][1]>>16)
lo=chunks[0][0]>>16; hi=chunks[-1][1]>>16
# fetch through complete BGZF blocks beyond last indexed block
r=requests.get(URL,headers={'Range':f'bytes={lo}-{hi+65536}'},timeout=120)
print('http',r.status_code,len(r.content),r.headers.get('content-range'));r.raise_for_status(); raw=r.content
chunks_dec=[]
pos=0
while pos+18<=len(raw) and raw[pos:pos+2]==b'\x1f\x8b':
 bsize=struct.unpack_from('<H',raw,pos+16)[0]+1
 if pos+bsize>len(raw): break
 try: dec=zlib.decompress(raw[pos:pos+bsize],31).decode()
 except Exception: dec=zlib.decompress(raw[pos:pos+bsize],16+zlib.MAX_WBITS).decode()
 chunks_dec.append(dec);pos+=bsize
lines=''.join(chunks_dec).splitlines()
out=[]
for line in lines:
 f=line.split('\t')
 if len(f)>12 and f[0]=='3':
  p=int(f[1])
  if beg0<p<=end0: out.append(line)
out=sorted(set(out),key=lambda x:int(x.split('\t')[1]))
print('blocks',pos,'lines',len(lines),'region rows',len(out))
for l in out[:3]: print(l)
open('/app/analysis/finngen_r12_ar_hrh1_region.tsv','w').write('\n'.join(out)+'\n')
