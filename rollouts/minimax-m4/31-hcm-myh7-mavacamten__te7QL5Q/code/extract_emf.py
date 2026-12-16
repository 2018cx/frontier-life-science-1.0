"""Extract embedded EMF streams from GraphPad Prism .pzf files."""
import struct,glob,os,sys
for f in glob.glob('/app/data/biostudies/*.pzf'):
 b=open(f,'rb').read(); starts=[]
 for off in range(len(b)-48):
  if b[off:off+4]==b'\x01\x00\x00\x00' and b[off+40:off+44]==b' EMF': starts.append(off)
 for j,start in enumerate(starts):
  pos=start; records=[]; ok=False
  while pos+8<=len(b):
   typ,size=struct.unpack_from('<II',b,pos)
   if size<8 or pos+size>len(b): break
   records.append((typ,size,pos)); pos+=size
   if typ==14: ok=True; break
  print(os.path.basename(f),j,'start',start,'records',len(records),'end',pos,'ok',ok,'types',sorted(set(t for t,_,_ in records)))
  if ok:
   out=f'/app/data/biostudies/{os.path.basename(f)}.{j}.emf'
   open(out,'wb').write(b[start:pos])
