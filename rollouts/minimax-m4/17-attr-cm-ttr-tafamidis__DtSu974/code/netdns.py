"""Tiny DNS-over-UDP resolver and requests helper for this environment.
The container's default resolver is unavailable, so resolve A records via 1.1.1.1
and patch socket.getaddrinfo for the duration of a Python process."""
import socket, struct, random, time, os, functools

def _encode_name(name):
    return b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'

def dns_query(name, server='1.1.1.1', timeout=5):
    ident=random.randrange(0,65536)
    q=struct.pack('!HHHHHH', ident, 0x0100, 1,0,0,0)+_encode_name(name)+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    try:
        s.sendto(q,(server,53)); data,_=s.recvfrom(4096)
    finally: s.close()
    if struct.unpack('!H',data[:2])[0] != ident: raise RuntimeError('dns id mismatch')
    qd,an,ns,ar=struct.unpack('!HHHH',data[4:12]); pos=12
    for _ in range(qd):
        while data[pos] != 0:
            pos += 1 + data[pos]
        pos += 5
    out=[]
    for _ in range(an):
        # name (compression safe)
        while True:
            l=data[pos]
            if l & 0xc0 == 0xc0:
                pos += 2; break
            pos += 1+l
            if l==0: break
        typ,cls,ttl,rdlen=struct.unpack('!HHIH',data[pos:pos+10]); pos+=10
        rd=data[pos:pos+rdlen]; pos+=rdlen
        if typ==1 and rdlen==4: out.append(socket.inet_ntoa(rd))
    return out

_cache={}
def resolve(host):
    if host in _cache: return _cache[host]
    try:
        ips=socket.gethostbyname_ex(host)[2]
    except Exception:
        ips=[]
    if not ips:
        ips=dns_query(host)
    _cache[host]=ips
    return ips

_orig_getaddrinfo=socket.getaddrinfo
def patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        return _orig_getaddrinfo(host,port,family,type,proto,flags)
    except Exception:
        ips=resolve(host)
        res=[]
        for ip in ips:
            try:
                res.extend(_orig_getaddrinfo(ip,port,family,type,proto,flags))
            except Exception: pass
        if not res: raise
        return res

def enable():
    socket.getaddrinfo=patched_getaddrinfo
