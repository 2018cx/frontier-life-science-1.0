"""Public-DNS-assisted requests helper for containers with a null resolver."""
import socket, struct, random, functools
import requests
DNS_SERVERS=[('8.8.8.8',53),('1.1.1.1',53)]
@functools.lru_cache(maxsize=1024)
def resolve_ipv4(host):
    if host in ('localhost','127.0.0.1'): return '127.0.0.1'
    if host.replace('.','').isdigit(): return host
    tid=random.randrange(65536); q=struct.pack('!HHHHHH',tid,0x100,1,0,0,0)
    q+=b''.join(bytes([len(x)])+x.encode() for x in host.split('.'))+b'\0'+struct.pack('!HH',1,1)
    err=None
    for srv in DNS_SERVERS:
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4)
        try:
            s.sendto(q,srv); data,_=s.recvfrom(4096); off=12
            def skip_name(off):
                while True:
                    n=data[off]
                    if n==0:return off+1
                    if n&0xc0==0xc0:return off+2
                    off+=1+n
            qd=struct.unpack('!H',data[4:6])[0]; an=struct.unpack('!H',data[6:8])[0]
            for _ in range(qd):off=skip_name(off)+4
            for _ in range(an):
                off=skip_name(off); typ,cls,ttl,ln=struct.unpack('!HHIH',data[off:off+10]);off+=10
                val=data[off:off+ln];off+=ln
                if typ==1 and ln==4:return socket.inet_ntoa(val)
        except Exception as e:err=e
        finally:s.close()
    raise err or RuntimeError('resolution failed')
_orig=socket.getaddrinfo
def getaddrinfo(host,port,*args,**kwargs):
    try:return _orig(host,port,*args,**kwargs)
    except socket.gaierror:return [(socket.AF_INET,socket.SOCK_STREAM,6,'',(resolve_ipv4(host),port))]
socket.getaddrinfo=getaddrinfo
def get(url,**kw):
    kw.setdefault('timeout',60);return requests.get(url,**kw)
