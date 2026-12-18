import gzip,struct,numpy as np,os,glob,pandas as pd
# parser following affyio generic XDA format
class R:
 def __init__(self,f): self.f=f
 def b(self,n): return self.f.read(n)
 def i32(self): return struct.unpack('>i',self.b(4))[0]
 def u32(self): return struct.unpack('>I',self.b(4))[0]
 def u16(self): return struct.unpack('>H',self.b(2))[0]
 def astr(self):
  n=self.i32(); return self.b(n).decode('latin1') if n else ''
 def awstr(self):
  n=self.i32(); return self.b(2*n).decode('utf-16-be') if n else ''
 def nvt(self): return (self.awstr(),self.astr(),self.awstr())
 def header(self):
  magic=self.b(1)[0]; ver=self.b(1)[0]; ng=self.i32(); first=self.u32(); return magic,ver,ng,first
 def data_header(self):
  dtype=self.astr(); uid=self.astr(); dt=self.awstr(); loc=self.awstr(); nn=self.i32(); vals=[self.nvt() for _ in range(nn)]; npar=self.i32(); pars=[self.data_header() for _ in range(npar)]; return vals,pars
 def data_set(self):
  first=self.u32(); last=self.u32(); name=self.awstr(); nnt=self.i32(); nts=[self.nvt() for _ in range(nnt)]; ncols=self.u32(); cols=[]
  for _ in range(ncols):
   cname=self.awstr(); ctype=self.b(1)[0]; csize=self.i32(); cols.append((cname,ctype,csize))
  nrows=self.u32(); return name,nts,cols,nrows

def parse(path):
 with gzip.open(path,'rb') as f:
  r=R(f); h=r.header(); dh=r.data_header()
  vals=dh[0]+sum([x[0] for x in dh[1]],[])
  # group
  nextg=r.u32(); firstdata=r.u32(); nds=r.i32(); gname=r.awstr()
  ds=r.data_set(); name,nts,cols,nrows=ds
  # data columns likely one intensity column; read rows
  colsdata=[]
  for cn,ct,cs in cols:
   if ct in (4,):
    arr=np.frombuffer(r.b(4*nrows),dtype='>i4').astype(np.float64)
   elif ct==6: arr=np.frombuffer(r.b(4*nrows),dtype='>f4').astype(np.float64)
   else: raise Exception((cn,ct,cs))
   colsdata.append(arr)
  return vals,ds,colsdata
if __name__=='__main__':
 fs=sorted(glob.glob('/app/data/geo/71347_cel/*.CEL.gz'))
 print('files',len(fs)); outs={}
 for f in fs:
  try:
   vals,ds,cols=parse(f); arr=cols[0]; outs[os.path.basename(f).split('_')[0]]=arr
   print(os.path.basename(f),len(arr),np.median(arr),arr.max(),ds[2][:2])
  except Exception as e: print('ERR',f,e)
 print('parsed',len(outs))
