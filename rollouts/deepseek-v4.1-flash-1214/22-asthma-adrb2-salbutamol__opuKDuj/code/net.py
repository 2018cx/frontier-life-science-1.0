"""Minimal DNS fallback for this container, whose local resolver is unavailable.
Public resolvers remain reachable over DNS and TCP; monkeypatching only translates
hostnames to A records while preserving normal TLS SNI and Host headers.
"""
import socket, struct, random
_DNS = ('1.1.1.1', 53)
_cache = {}
def _skip_name(buf, off):
    while True:
        n=buf[off]
        if n == 0: return off+1
        if n & 0xC0 == 0xC0: return off+2
        off += 1+n
def _decode_name(buf, off, depth=0):
    labels=[]; next_off=None
    while True:
        n=buf[off]
        if n == 0:
            if next_off is None: next_off=off+1
            return '.'.join(labels), next_off
        if n & 0xC0 == 0xC0:
            ptr=((n&0x3F)<<8)|buf[off+1]
            if next_off is None: next_off=off+2
            x,_=_decode_name(buf,ptr,depth+1); labels += x.split('.') if x else []
            return '.'.join(labels), next_off
        if depth>10: raise RuntimeError('CNAME loop')
        labels.append(buf[off+1:off+1+n].decode()); off += 1+n
def resolve(host):
    host=host.rstrip('.')
    if host in _cache: return _cache[host]
    try:
        ip=socket.inet_aton(host); out=[host]
    except OSError:
        q=b''.join(bytes([len(x)])+x.encode() for x in host.split('.'))+b'\0'
        tid=random.randrange(65536)
        pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+q+struct.pack('!HH',1,1)
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4)
        s.sendto(pkt,_DNS); data,_=s.recvfrom(65535); s.close()
        ident,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12])
        if ident!=tid or not(flags&0x8000): raise OSError('invalid DNS response')
        off=12
        for _ in range(qd): _,off=_decode_name(data,off); off+=4
        out=[]; aliases={}
        for _ in range(an):
            owner,off=_decode_name(data,off); typ,cls,ttl,rdlen=struct.unpack('!HHIH',data[off:off+10]); off+=10
            rdata_off=off
            if typ==5:
                target,_=_decode_name(data,off); aliases[owner.lower()]=target
            elif typ==1 and rdlen==4:
                out.append(socket.inet_ntoa(data[off:off+4]))
            off+=rdlen
        # Responses here contain an A for a CNAME target; use all final A records.
    if not out: raise OSError(f'no A record for {host}')
    _cache[host]=out; return out
if not getattr(socket.getaddrinfo,'_task_patched',False):
    _orig=socket.getaddrinfo
    def getaddrinfo(host,port,family=0,type=0,proto=0,flags=0):
        if host is None or (family not in (0,socket.AF_INET)): return _orig(host,port,family,type,proto,flags)
        hosts=[host] if not isinstance(host,str) else [host]
        result=[]
        for h in hosts:
            for ip in resolve(h):
                # Preserve AF_INET tuple shape; SOCK_STREAM by default.
                for st in ([type] if type else [socket.SOCK_STREAM]):
                    result.append((socket.AF_INET,st,proto or (socket.IPPROTO_TCP if st==socket.SOCK_STREAM else 0),'',(ip,port or 0)))
        return result
    getaddrinfo._task_patched=True
    socket.getaddrinfo=getaddrinfo
