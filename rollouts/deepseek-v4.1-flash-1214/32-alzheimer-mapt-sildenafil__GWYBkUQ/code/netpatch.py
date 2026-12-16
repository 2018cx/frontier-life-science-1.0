"""Minimal public DNS fallback because the container resolver has no upstream.
It sends standard DNS A queries directly to 8.8.8.8 and patches socket.getaddrinfo.
"""
import socket, struct, random, re
DNS_SERVER = '8.8.8.8'

def _skip_name(data, off):
    labels=[]; seen=set()
    while off < len(data):
        n=data[off]
        if n==0: return '.'.join(labels), off+1
        if n & 0xc0 == 0xc0:
            ptr=((n&0x3f)<<8)|data[off+1]
            tail,_=_skip_name(data,ptr)
            if tail: labels.append(tail)
            return '.'.join(labels), off+2
        off+=1; labels.append(data[off:off+n].decode(errors='replace')); off+=n
    return '.'.join(labels), off

def _udp_query(name, qtype=1, server=DNS_SERVER):
    tid=random.randrange(65536)
    qn=b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'
    pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qn+struct.pack('!HH',qtype,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4)
    try:
        s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
    finally: s.close()
    return data

def resolve_a(name, cache={}):
    key=name.rstrip('.').lower()
    if key in cache: return cache[key]
    if re.fullmatch(r'\d+\.\d+\.\d+\.\d+',key): return [key]
    data=_udp_query(key)
    _,_,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
    for _ in range(qd):
        _,off=_skip_name(data,off); off+=4
    answers=[]; cnames={}; arecs={}
    for _ in range(an):
        owner,off=_skip_name(data,off); typ,cl,ttl,rdlen=struct.unpack('!HHIH',data[off:off+10]); off+=10
        if typ==1 and rdlen==4:
            arecs.setdefault(owner.lower(),[]).append(socket.inet_ntoa(data[off:off+4]))
        elif typ==5:
            target,_=_skip_name(data,off); cnames[owner.lower()]=target.lower()
        off+=rdlen
    cur=key; seen=set(); ips=[]
    while cur not in seen:
        seen.add(cur); ips += arecs.get(cur,[])
        if not ips and cur in cnames: cur=cnames[cur]
        else: break
    cache[key]=ips
    return ips

_old_getaddrinfo=socket.getaddrinfo
def _patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try: return _old_getaddrinfo(host,port,family,type,proto,flags)
    except socket.gaierror:
        if host is None: raise
        h=host.decode() if isinstance(host,bytes) else host
        ips=resolve_a(h)
        if not ips: raise
        out=[]
        for ip in ips:
            out.extend(_old_getaddrinfo(ip,port,socket.AF_INET,type,proto,flags))
        return out
socket.getaddrinfo=_patched_getaddrinfo
