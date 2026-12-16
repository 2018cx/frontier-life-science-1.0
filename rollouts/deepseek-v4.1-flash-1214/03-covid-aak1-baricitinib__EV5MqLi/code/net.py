import socket, struct, random, requests

def dns_a(name, server='8.8.8.8'):
    tid=random.randrange(65536)
    q=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4); s.sendto(q,(server,53)); data,_=s.recvfrom(4096)
    _,_,qd,an,_,_=struct.unpack('!HHHHHH',data[:12]); off=12
    def skipname(off):
        while True:
            n=data[off]
            if n & 0xc0 == 0xc0: return off+2
            off+=1
            if n==0: return off
            off+=n
    for _ in range(qd): off=skipname(off)+4
    out=[]
    for _ in range(an):
        off=skipname(off); typ,cls,ttl,ln=struct.unpack('!HHIH',data[off:off+10]); off+=10
        if typ==1 and ln==4: out.append((typ,socket.inet_ntoa(data[off:off+4])))
        off+=ln
    if not out: raise socket.gaierror(f'No A record for {name}')
    return out

def patch_dns():
    orig=socket.getaddrinfo
    def ga(host,port,*args,**kwargs):
        if isinstance(host,str) and not host.replace('.','').isdigit() and host not in ('localhost',):
            try: return [(socket.AF_INET,socket.SOCK_STREAM,6,'',(ip,port)) for _,ip in dns_a(host)]
            except Exception: return orig(host,port,*args,**kwargs)
        return orig(host,port,*args,**kwargs)
    socket.getaddrinfo=ga
    return orig

patch_dns()
def get(url,**kw):
    kw.setdefault('timeout',60)
    r=requests.get(url,**kw); r.raise_for_status(); return r
