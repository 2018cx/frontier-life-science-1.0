"""Small DNS-over-UDP workaround for the container's nonfunctional default resolver."""
import socket, struct, random, functools
DNS_SERVER = ('8.8.8.8', 53)

def _skip_name(buf, off):
    labels=0
    while True:
        n=buf[off]
        if n==0: return off+1
        if n & 0xC0 == 0xC0: return off+2
        off += 1+n
        labels += 1
        if labels>100: raise ValueError('DNS name loop')

def _read_name(buf, off):
    parts=[]; end=None
    while True:
        n=buf[off]
        if n==0:
            if end is None: end=off+1
            break
        if n & 0xC0 == 0xC0:
            if end is None: end=off+2
            off=((n&0x3f)<<8)|buf[off+1]
            continue
        off+=1; parts.append(buf[off:off+n].decode('ascii','replace')); off+=n
    return '.'.join(parts).lower(),end

@functools.lru_cache(maxsize=1024)
def resolve_a(host):
    tid=random.randrange(65536)
    qname=b''.join(bytes([len(x)])+x.encode() for x in host.rstrip('.').split('.'))+b'\0'
    q=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qname+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(5)
    try:
        s.sendto(q,DNS_SERVER); buf,_=s.recvfrom(4096)
    finally: s.close()
    if buf[:2] != q[:2]: raise OSError('DNS transaction mismatch')
    flags,qd,an,ns,ar=struct.unpack('!HHHHH',buf[2:12]); off=12
    for _ in range(qd): _,off=_read_name(buf,off); off+=4
    ips=[]
    for _ in range(an):
        _,off=_read_name(buf,off); typ,cls,ttl,ln=struct.unpack('!HHIH',buf[off:off+10]); off+=10
        if typ==1 and ln==4: ips.append(socket.inet_ntoa(buf[off:off+4]))
        off+=ln
    if not ips: raise OSError(f'no IPv4 answer for {host}')
    return tuple(ips)

_orig_getaddrinfo=socket.getaddrinfo
def install():
    def getaddrinfo(host,port,family=0,type=0,proto=0,flags=0):
        if host in (None,'localhost') or (isinstance(host,str) and (host.replace('.','').isdigit() or ':' in host)):
            return _orig_getaddrinfo(host,port,family,type,proto,flags)
        ips=resolve_a(host)
        out=[]
        for ip in ips:
            for socktype in ([type] if type else [socket.SOCK_STREAM,socket.SOCK_DGRAM]):
                out.append((socket.AF_INET,socktype,proto or (socket.IPPROTO_TCP if socktype==socket.SOCK_STREAM else socket.IPPROTO_UDP),'',(ip,int(port or 0))))
        return out
    socket.getaddrinfo=getaddrinfo
