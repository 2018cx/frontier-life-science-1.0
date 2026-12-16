import struct,gzip
p='/app/analysis/raw/GCST90476021.h.tsv.gz.tbi';d=gzip.open(p,'rb').read();off=4
def take(fmt):
 global off
 x=struct.unpack_from(fmt,d,off);off+=struct.calcsize(fmt);return x[0] if len(x)==1 else x
nref=take('<I');fmt=take('<i');colseq=take('<i');colbeg=take('<i');colend=take('<i');meta=take('<i');skip=take('<i');lnm=take('<i');names=d[off:off+lnm].split(b'\0')[:-1];off+=lnm
print('nref',nref,'format',fmt,'cols',colseq,colbeg,colend,'meta',meta,'skip',skip,'names',names)
for ri in range(nref):
 nbin=take('<i');bins={}
 for _ in range(nbin):
  bid=take('<I');nc=take('<I');chunks=struct.unpack_from('<'+'Q'*(2*nc),d,off);off+=16*nc;bins[bid]=chunks
 nintv=take('<i');lin=struct.unpack_from('<'+'Q'*nintv,d,off);off+=8*nintv
 print(ri,names[ri],'bins',nbin,'intv',nintv,'firstbins',list(bins)[:5])
