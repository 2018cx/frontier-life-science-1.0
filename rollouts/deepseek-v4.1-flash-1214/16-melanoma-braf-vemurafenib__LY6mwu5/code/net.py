"""Tiny A-record resolver workaround for this container's broken embedded DNS."""
import socket, struct, random, functools
DNS_SERVER=('192.168.65.1',53)

def _skip_name(packet, off):
    while True:
        n=packet[off]
        if n==0:return off+1
        if n&0xC0==0xC0:return off+2
        off+=1+n

def resolve_all_a(host):
    if host in ('localhost','127.0.0.1'): return '127.0.0.1'
    try: return socket.inet_aton(host) and host
    except OSError: pass
    qid=random.randrange(65536)
    q=struct.pack('!HHHHHH',qid,0x100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in host.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(4);s.sendto(q,DNS_SERVER); data,_=s.recvfrom(4096);s.close()
    _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
    if flags&15: raise socket.gaierror(f'DNS error {flags&15} for {host}')
    for _ in range(qd): off=_skip_name(data,off)+4
    out=[]
    for _ in range(an):
        off=_skip_name(data,off); typ,cls,ttl,ln=struct.unpack('!HHIH',data[off:off+10]);off+=10
        if typ==1 and ln==4:out.append(socket.inet_ntoa(data[off:off+4]))
        off+=ln
    if not out: raise socket.gaierror(f'No A record for {host}')
    return out

@functools.lru_cache(None)
def _getaddrinfo(host,port,family=0,type=0,proto=0,flags=0):
    ips=resolve_all_a(host)
    return [(socket.AF_INET,socket.SOCK_STREAM,proto or socket.IPPROTO_TCP,'',(ip,port)) for ip in ips]

def install():
    socket.getaddrinfo=_getaddrinfo
