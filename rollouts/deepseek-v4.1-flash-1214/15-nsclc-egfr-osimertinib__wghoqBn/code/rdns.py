import socket,struct,random,sys
for name in sys.argv[1:]:
 try:
  tid=random.randrange(65536); p=struct.pack('!HHHHHH',tid,0x100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in name.split('.'))+b'\0'+struct.pack('!HH',1,1)
  s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(3);s.sendto(p,('1.1.1.1',53)); d=s.recv(2048)
  hdr=struct.unpack('!HHHHHH',d[:12]); off=12
  for _ in range(hdr[2]): off=d.index(b'\0',off)+5
  ips=[]
  for _ in range(hdr[3]):
   if d[off]&0xc0==0xc0: off+=2
   else: off=d.index(b'\0',off)+1
   typ,cls,ttl,rl=struct.unpack('!HHIH',d[off:off+10]); off+=10
   if typ==1 and rl==4: ips.append(socket.inet_ntoa(d[off:off+4]))
   off+=rl
  print(name,','.join(ips))
 except Exception as e: print(name,'ERROR',e)
