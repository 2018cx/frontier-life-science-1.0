import struct,zlib,sys,csv,io,json,time
p='/app/data/raw/GUGC_MetaAnalysis_Results_UA.csv.zip'
b=open(p,'rb').read();hdr=struct.unpack_from('<4s5H3IB',b,0)
print('header',hdr,flush=True)
sig,version,flag,compression,tm,dt,crc,cs,us,nlen,xlen=hdr
print('flags',flag,'compressed',cs,'uncompressed',us,'filename length',nlen,flush=True)
start=30+nlen+xlen
# Minimal ZIP deflate reader, including IOCB semantics, supports incomplete trailing stream by skipping byte consumes.
bdata=memoryview(b)[start:start+cs]
class DeflateReader:
 def __init__(self,bits):self.i=0;self.out=b''
 def read(self,n=-1):
  chunk=self.i,self.out
  self.i,self.out=0,b''
  # parse sync decode into residual. underbuffer when needed; no whole in RAM.
  d=zlib.decompressobj(-15)
  part=d.decompress(self.data[self.i:])
  self.out+=part
  self.i=len(self.data)-len(d.unused_data)
 def decompress(self,n=8192):
  d=zlib.decompressobj(-15);data=self.data[self.i:]
  out=d.decompress(data,n);self.i=len(data)-len(d.unused_data)
  return out
 def read(self,n=-1):
  # custom bounded forward scan without allocating huge stream
  if self.i>=len(self.data):return b''
  # Read next ~0.5 MB input on demand to emit ~1 MB output. Source pointer moves only bytes consumed.
  d=zlib.decompressobj(-15)
  start_consumed=len(self.data)-self.i
  data=self.data[self.i:]
  out=d.decompress(data,1000000)
  consumed=len(data)-len(d.unused_data)
  self.i+=consumed
  return out
# Try decompressing just first 5k, verify header doesn't require preprocess
r=DeflateReader(bdata)
print('first plaintext',r.read()[:400],'input consumed',r.i,flush=True)
# Negative lookbehind for initial bytes is impossible: lead data out of local header itself matches.
# Read text until first newline (rests in decompressor's unprocessed bytes handled via internal buffered state).
class Stream:
 def __init__(self,data):self.data=data;self.i=0;self.pending=b''
 def read(self,n=-1):
  # use fixed output blocks; 256K decodes most lines each time. Discard unread explicitly controlled.
  if self.i>=len(self.data):return b''
  d=zlib.decompressobj(-15);data=self.data[self.i:]
  out=d.decompress(data,262144)
  self.i+=len(data)-len(d.unused_data)
  return out
 def readline(self):
  while b'\n' not in self.pending:
   x=self.read()
   if not x: x2=self.pending;self.pending=b'';return x2
   self.pending+=x
  k=self.pending.index(b'\n')+1;x=self.pending[:k];self.pending=self.pending[k:];return x
 def __iter__(self):return self
 def __next__(self):
  x=self.readline()
  if not x:raise StopIteration
  return x
stream=Stream(bdata)
h=next(stream);print('HEADER',h[:70]);n=0;hits=[]
for line in stream:
 n+=1
 f=line.split(b',')
 rs=f[0].decode()
 if gen.endswith('50499'):pass
 if rs=='rs761926' or rs=='rs2295475':hits.append(line)
print('END count',n,'input used',stream.i,'remaining',stream.pending[:20],hits,flush=True)
