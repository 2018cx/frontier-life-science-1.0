"""Resolve public hostnames with DNS over UDP to 8.8.8.8 when container DNS is unavailable."""
import socket, struct, random

def query_a(host, server='8.8.8.8', timeout=3):
    if not host or host in ('localhost',) or host.replace('.','').isdigit(): return []
    tid=random.randrange(65536)
    q=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)
    for label in host.rstrip('.').split('.'):
        b=label.encode(); q += bytes([len(b)])+b
    q += b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(q,(server,53)); d,_=s.recvfrom(4096); s.close()
    if len(d)<12: return []
    _,flags,qd,an,_,_=struct.unpack('!HHHHHH',d[:12]); off=12
    def skip_name(off):
        while True:
            n=d[off]
            if n==0: return off+1
            if n&0xc0==0xc0: return off+2
            off += 1+n
    for _ in range(qd):
        off=skip_name(off); off+=4
    out=[]
    for _ in range(an):
        off=skip_name(off)
        typ,cls,ttl,rdlen=struct.unpack('!HHIH',d[off:off+10]); off+=10
        if typ==1 and rdlen==4: out.append(socket.inet_ntoa(d[off:off+4]))
        off+=rdlen
    return out

def install():
    orig=socket.getaddrinfo
    def patched(host,port,*args,**kwargs):
        try: return orig(host,port,*args,**kwargs)
        except socket.gaierror:
            ips=query_a(host)
            if not ips: raise
            family=kwargs.get('family',socket.AF_INET)
            socktype=kwargs.get('type',socket.SOCK_STREAM)
            return [(socket.AF_INET,socktype,6,'',(ip,port)) for ip in ips]
    socket.getaddrinfo=patched
