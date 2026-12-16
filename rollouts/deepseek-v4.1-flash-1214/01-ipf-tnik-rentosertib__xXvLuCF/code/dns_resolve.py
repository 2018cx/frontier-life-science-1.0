#!/usr/bin/env python3
import socket,struct,random,sys
DNS=('192.168.64.1',53)
def enc(name): return b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'
def skip(d,p):
 while True:
  n=d[p]
  if n==0:return p+1
  if n&0xc0==0xc0:return p+2
  p+=1+n
def resolve(name,qtype=1):
 tid=random.randrange(65536); q=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+enc(name)+struct.pack('!HH',qtype,1)
 s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(3);s.sendto(q,DNS);d,_=s.recvfrom(4096)
 _,fl,qd,an,ns,ar=struct.unpack('!HHHHHH',d[:12]);p=12
 for _ in range(qd):p=skip(d,p)+4
 out=[]
 for _ in range(an):
  p=skip(d,p); typ,cl,ttl,ln=struct.unpack('!HHIH',d[p:p+10]);p+=10; rd=d[p:p+ln];p+=ln
  if typ==1 and ln==4:out.append(socket.inet_ntoa(rd))
  elif typ==28 and ln==16:out.append(socket.inet_ntop(socket.AF_INET6,rd))
 return out
if __name__=='__main__':
 for n in sys.argv[1:]: print(n,*resolve(n,28),*resolve(n,1))
