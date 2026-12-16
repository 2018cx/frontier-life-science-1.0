#!/usr/bin/env python3
"""Fetch public HTTPS URLs through direct DNS (1.1.1.1/8.8.8.8), bypassing broken container DNS."""
import socket, struct, random, sys, urllib.request
_orig_getaddrinfo = socket.getaddrinfo
_cache = {}

def dns_a(host):
    if host in _cache: return _cache[host]
    if host in ('localhost',): return ['127.0.0.1']
    try:
        socket.inet_aton(host); _cache[host]=[host]; return _cache[host]
    except OSError: pass
    for server in ('1.1.1.1','8.8.8.8'):
        tid=random.randrange(65536)
        qn=b''.join(bytes([len(x)])+x.encode() for x in host.rstrip('.').split('.'))+b'\0'
        msg=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qn+struct.pack('!HH',1,1)
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(3)
        try:
            s.sendto(msg,(server,53)); data,_=s.recvfrom(4096)
        except OSError: continue
        finally: s.close()
        if len(data)<12 or struct.unpack('!H',data[:2])[0]!=tid: continue
        an=struct.unpack('!H',data[6:8])[0]; off=12
        def skip_name(p):
            while True:
                n=data[p]
                if n==0: return p+1
                if n&0xc0==0xc0: return p+2
                p+=1+n
        for _ in range(struct.unpack('!H',data[4:6])[0]): off=skip_name(off)+4
        out=[]
        for _ in range(an):
            off=skip_name(off); typ,cls,ttl,rdl=struct.unpack('!HHIH',data[off:off+10]); off+=10
            if typ==1 and rdl==4: out.append(socket.inet_ntoa(data[off:off+4]))
            off+=rdl
        if out:
            _cache[host]=out; return out
    raise socket.gaierror(socket.EAI_NONAME, host)

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if host is None or isinstance(host, str) and host in ('', 'localhost'):
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    ips=dns_a(host)
    # modern requests expects AF_INET results; fall back to original for IP literals.
    if host in ips: return _orig_getaddrinfo(host, port, family, type, proto, flags)
    return _orig_getaddrinfo(ips[0], port, family, type, proto, flags)
socket.getaddrinfo=getaddrinfo

def fetch(url, out=None, timeout=60):
    req=urllib.request.Request(url,headers={'User-Agent':'evidence-rebuild/1.0'})
    with urllib.request.urlopen(req,timeout=timeout) as r:
        b=r.read()
        if out:
            open(out,'wb').write(b)
        return b

if __name__=='__main__':
    b=fetch(sys.argv[1],sys.argv[2] if len(sys.argv)>2 else None)
    print(len(b), (sys.argv[2] if len(sys.argv)>2 else ''))
