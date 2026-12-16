import socket,struct,random,sys
name=sys.argv[1]
qid=random.randrange(65536); labels=name.rstrip('.').split('.')
q=struct.pack('!HHHHHH',qid,0x0100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in labels)+b'\0'+struct.pack('!HH',1,1)
s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(5)
for server in ['8.8.8.8','1.1.1.1']:
 try:
  s.sendto(q,(server,53)); d,_=s.recvfrom(4096)
  if d[:2]!=struct.pack('!H',qid) or struct.unpack('!H',d[2:4])[0]&3: continue
  an=struct.unpack('!H',d[6:8])[0]; off=12
  def skip(off):
   while True:
    n=d[off]
    if n==0:return off+1
    if n&0xC0==0xC0:return off+2
    off+=n+1
  for i in range(struct.unpack('!H',d[4:6])[0]):off=skip(off)+4
  for i in range(an):
   off=skip(off); typ,cls,ttl,ln=struct.unpack('!HHIH',d[off:off+10]);off+=10
   if typ==1 and ln==4: print(socket.inet_ntoa(d[off:off+4]))
   off+=ln
  break
 except Exception as e: pass
