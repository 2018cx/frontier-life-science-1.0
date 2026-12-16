"""Resolve public A records directly when Docker's local DNS is unavailable."""
import socket, struct, random

_cache = {}
def query_a(name, server='1.1.1.1'):
    if name in _cache: return _cache[name]
    tid=random.randrange(65536)
    q=b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',1,1)
    pkt=struct.pack('!HHHHHH',tid,0x100,1,0,0,0)+q
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(5)
    s.sendto(pkt,(server,53)); d,_=s.recvfrom(2048)
    _,flags,qd,an,_,_=struct.unpack('!HHHHHH',d[:12])
    if flags & 15: raise OSError(f'DNS error for {name}: {flags & 15}')
    off=12
    def skip(o):
        while True:
            n=d[o]
            if n & 0xC0 == 0xC0: return o+2
            o += 1+n
            if n==0: return o
    for _ in range(qd): off=skip(off)+4
    ips=[]
    for _ in range(an):
        off=skip(off); typ,cl,ttl,rdlen=struct.unpack('!HHIH',d[off:off+10]); off+=10
        r=d[off:off+rdlen]; off+=rdlen
        if typ==1 and rdlen==4: ips.append(socket.inet_ntoa(r))
    if not ips: raise OSError(f'no A record for {name}')
    _cache[name]=ips[0]; _cache[name+'#all']=ips; return ips[0]

_orig=socket.getaddrinfo
def patched(host,port,*args,**kwargs):
    try: return _orig(host,port,*args,**kwargs)
    except socket.gaierror:
        ip=query_a(host)
        return _orig(ip,port,*args,**kwargs)
socket.getaddrinfo=patched
