#!/usr/bin/env python3
"""Environment-local DNS helper: resolve A records over UDP directly, then return them to libc callers."""
import socket, struct, random, time
_cache = {}
def resolve_a(name):
    if name in _cache and time.time()-_cache[name][0] < 300: return _cache[name][1]
    tid=random.randrange(65536)
    qn=b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'
    pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qn+struct.pack('!HH',1,1)
    out=[]
    for server in ('1.1.1.1','8.8.8.8'):
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(2)
        try:
            s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
        except Exception: continue
        if len(data)<12: continue
        _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12])
        off=12
        def skip(o):
            while data[o]:
                if data[o]&0xC0==0xC0: return o+2
                o += 1+data[o]
            return o+1
        for _ in range(qd): off=skip(off)+4
        for _ in range(an):
            off=skip(off)
            typ,cls,ttl,rdl=struct.unpack('!HHIH',data[off:off+10]); off+=10
            rd=data[off:off+rdl]; off+=rdl
            if typ==1 and rdl==4: out.append(socket.inet_ntoa(rd))
            elif typ==5:
                # explicit CNAME then resolve recursively
                pos=0; labels=[]
                while pos<len(rd):
                    l=rd[pos]
                    if l==0: break
                    labels.append(rd[pos+1:pos+1+l].decode(errors='ignore')); pos+=l+1
                ext=resolve_a('.'.join(labels))
                out.extend([x for x in ext if x not in out])
        if out: break
    _cache[name]=(time.time(),out)
    return out

_orig_getaddrinfo = socket.getaddrinfo
def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if isinstance(host,str):
        try:
            ips=resolve_a(host)
            if ips:
                res=[]
                for ip in ips:
                    res.extend(_orig_getaddrinfo(ip,port,socket.AF_INET,type,proto,flags))
                return res
        except Exception:
            pass
    return _orig_getaddrinfo(host,port,family,type,proto,flags)
def install():
    socket.getaddrinfo=_getaddrinfo
if __name__=='__main__': print(resolve_a(__import__('sys').argv[1]))
