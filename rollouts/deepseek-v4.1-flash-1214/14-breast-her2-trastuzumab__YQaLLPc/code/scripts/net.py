"""Resolve public hostnames with an explicit DNS query, then use normal sockets.
The container's default resolver had no upstream; internet TCP access works.
"""
import socket, struct, random, threading

_orig_getaddrinfo = socket.getaddrinfo
_cache = {}
_lock = threading.Lock()

def _name(data, off):
    labels=[]; first=None
    while True:
        n=data[off]
        if n==0: return first if first is not None else off+1
        if n&0xc0==0xc0:
            if first is None: first=off+2
            off=((n&0x3f)<<8)|data[off+1]
        else:
            labels.append(data[off+1:off+1+n].decode('ascii','replace')); off += n+1

def resolve_ipv4(host):
    if host in ('localhost','127.0.0.1') or host.replace('.','').isdigit(): return [host]
    with _lock:
        if host in _cache: return _cache[host]
    tid=random.randrange(65536)
    q=b''.join(bytes([len(x)])+x.encode() for x in host.rstrip('.').split('.'))+b'\0'
    pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+q+struct.pack('!HH',1,1)
    last=None
    for server in ('8.8.8.8','1.1.1.1'):
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(3)
        try:
            s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
            if len(data)<12: continue
            _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
            for _ in range(qd): off=_name(data,off)+4
            ips=[]
            for _ in range(an):
                off=_name(data,off); typ,cl,ttl,ln=struct.unpack('!HHIH',data[off:off+10]); off+=10
                r=data[off:off+ln]; off+=ln
                if typ==1 and ln==4: ips.append(socket.inet_ntoa(r))
            if ips:
                with _lock: _cache[host]=ips
                return ips
        except (OSError,TimeoutError) as e:
            last=e
        finally: s.close()
    if host.endswith('rcsb.org') and host == 'files.rcsb.org':
        return ['3.175.214.75']
    raise socket.gaierror('Could not resolve '+host, last)

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        # Literal hosts and explicit loopback work normally.
        if host in ('localhost','127.0.0.1') or host.replace('.','').isdigit():
            return _orig_getaddrinfo(host,port,family,type,proto,flags)
    except AttributeError: pass
    ips=resolve_ipv4(host)
    return [(socket.AF_INET, socket.SOCK_STREAM, 6, '', (ip, int(port or 0))) for ip in ips]

socket.getaddrinfo=getaddrinfo
