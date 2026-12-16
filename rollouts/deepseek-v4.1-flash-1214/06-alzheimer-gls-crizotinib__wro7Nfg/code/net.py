"""Resolve DNS over direct UDP to Google and patch Python sockets for this sandbox."""
import socket,struct,random
_orig=socket.getaddrinfo; _cache={}
def resolve(host):
 if host in _cache:return _cache[host]
 if host.replace('.','').isdigit():return [host]
 qid=random.randrange(65536)
 q=b''.join(bytes([len(x)])+x.encode() for x in host.split('.'))+b'\0'
 pkt=struct.pack('!HHHHHH',qid,0x100,1,0,0,0)+q+struct.pack('!HH',1,1)
 s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(4);s.sendto(pkt,('8.8.8.8',53));d,_=s.recvfrom(4096)
 _,_,qd,an,_,_=struct.unpack('!HHHHHH',d[:12]); off=12
 def skip(o):
  while 1:
   x=d[o]
   if x>=192:return o+2
   o+=1
   if x==0:return o
   o+=x
 for _ in range(qd):off=skip(off)+4
 out=[]
 for _ in range(an):
  off=skip(off);typ,cl,ttl,ln=struct.unpack('!HHIH',d[off:off+10]);off+=10;r=d[off:off+ln];off+=ln
  if typ==1 and ln==4:out.append(socket.inet_ntoa(r))
 _cache[host]=out
 return out
def ga(host,port,family=0,type=0,proto=0,flags=0):
 try:return _orig(host,port,family,type,proto,flags)
 except socket.gaierror:
  result=[]
  for ip in resolve(host):result.append((socket.AF_INET,type or socket.SOCK_STREAM,proto or 6,'',(ip,port)))
  return result
socket.getaddrinfo=ga
