import socket,struct,random,sys

def lookup(name, server='8.8.8.8'):
    tid=random.randrange(65536)
    q=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in name.split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(3); s.sendto(q,(server,53)); data,_=s.recvfrom(4096)
    _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
    def skipname(off):
      while True:
       n=data[off]
       if n&0xc0==0xc0:return off+2
       off+=1
       if n==0:return off
       off+=n
    for _ in range(qd): off=skipname(off)+4
    out=[]
    for _ in range(an):
      off=skipname(off); typ,cls,ttl,ln=struct.unpack('!HHIH',data[off:off+10]); off+=10
      if typ==1 and ln==4: out.append(socket.inet_ntoa(data[off:off+4]))
      off+=ln
    return out
if __name__=='__main__': print(*lookup(sys.argv[1]),sep='\n')
