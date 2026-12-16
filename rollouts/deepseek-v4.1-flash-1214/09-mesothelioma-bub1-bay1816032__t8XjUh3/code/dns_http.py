#!/usr/bin/env python3
"""HTTP helper for this environment: resolve public names via direct DNS over UDP."""
import socket, struct, random, ipaddress, os, sys

_cache={}
def dns_a(name, server='8.8.8.8'):
    if name in _cache: return _cache[name]
    tid=random.randrange(65536)
    q=b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'
    pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+q+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(5); s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096); s.close()
    if struct.unpack('!H',data[:2])[0]!=tid: raise OSError('DNS transaction mismatch')
    flags,qd,an=struct.unpack('!HHH',data[2:8])
    if not flags&0x8000 or (flags&15): raise OSError(f'DNS failure for {name}: {flags&15}')
    off=12
    def skip(off):
        while True:
            n=data[off]
            if n==0:return off+1
            if n&0xc0==0xc0:return off+2
            off+=1+n
    for _ in range(qd): off=skip(off)+4
    ips=[]
    for _ in range(an):
        off=skip(off); typ,cls,ttl,ln=struct.unpack('!HHIH',data[off:off+10]); off+=10
        if typ==1 and ln==4: ips.append(socket.inet_ntoa(data[off:off+4]))
        off+=ln
    if not ips: raise OSError(f'No A record for {name}')
    _cache[name]=ips[0]; return ips[0]

_orig=socket.getaddrinfo
def patched(host,port,family=0,type=0,proto=0,flags=0):
    try: ipaddress.ip_address(host)
    except: host=dns_a(host)
    return _orig(host,port,family,type,proto,flags)
socket.getaddrinfo=patched

def main():
    if len(sys.argv)!=3:
        print('usage: dns_http.py URL OUTPUT',file=sys.stderr);return 2
    import requests
    u,out=sys.argv[1:]
    r=requests.get(u,timeout=120,headers={'User-Agent':'Mozilla/5.0 public-data-analysis'})
    r.raise_for_status();open(out,'wb').write(r.content)
    print(r.status_code,len(r.content),r.url)
if __name__=='__main__':sys.exit(main())
