#!/usr/bin/env python3
import gzip,struct,sys
p=sys.argv[1];b=gzip.decompress(open(p,'rb').read());print('raw block',len(b),'magic',b[:4],'nref',struct.unpack('<I',b[4:8])[0])
fmt=struct.unpack('<IIIIIII',b[8:36]);print('format col_seq col_beg col_end meta skip l_nm',fmt)
off=36;l_nm=fmt[-1];names=b[off:off+l_nm].split(b'\0');off+=l_nm;print('names',names)
refs={}
for ref in range(fmt[0]):
 n_bin=struct.unpack('<I',b[off:off+4])[0];off+=4;bins=[]
 for z in range(n_bin):
  binid,nchunk=struct.unpack('<II',b[off:off+8]);off+=8
  chunks=[struct.unpack('<QQ',b[off+16*k:off+16*k+16]) for k in range(nchunk)];off+=16*nchunk
  bins.append((binid,chunks))
 n_intv=struct.unpack('<I',b[off:off+4])[0];off+=4
 lin=struct.unpack('<'+'Q'*n_intv,b[off:off+8*n_intv]);off+=8*n_intv
 refs[ref]={'bins':bins,'lin':lin}
 print(ref,names[ref].decode(),'nbins',len(bins),'nlin',n_intv,'off',off)
for ref in [15,16]:
 if ref in refs:
  cs=[c for _,cc in refs[ref]['bins'] for c in cc if c[0]!=0]
  print('REF',ref,names[ref],'nchunks',len(cs),'minbeg',min(x[0] for x in cs),'maxend',max(x[1] for x in cs),'lin nonzero',sum(x>0 for x in refs[ref]['lin']))
  print('first/last',sorted(cs)[:3],sorted(cs)[-3:])
