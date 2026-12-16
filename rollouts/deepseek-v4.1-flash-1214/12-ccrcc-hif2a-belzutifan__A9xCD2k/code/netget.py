#!/usr/bin/env python3
import sys, struct, socket, random, urllib.request
DNS='192.168.172.1'
def dns_a(host):
    tid=random.randrange(65536)
    q=host.rstrip('.')
    msg=struct.pack('!HHHHHH',tid,0x100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in q.split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(3);s.sendto(msg,(DNS,53));d,_=s.recvfrom(4096);s.close()
    if d[:2]!=msg[:2]: raise OSError('bad DNS transaction')
    i=12
    while d[i]: i+=1+d[i]
    i+=5
    an=struct.unpack('!H',d[6:8])[0]; out=[]
    for _ in range(an):
        if d[i]&0xc0==0xc0: i+=2
        else:
            while d[i]: i+=1+d[i]
            i+=1
        typ,cl,ttl,l=struct.unpack('!HHIH',d[i:i+10]);i+=10
        if typ==1: out.append('.'.join(map(str,d[i:i+4])))
        i+=l
    if not out: raise OSError(f'no A record for {host}')
    return out
_orig=socket.getaddrinfo
def patched(host,port,family=0,type=0,proto=0,flags=0):
    if host in ('localhost','127.0.0.1') or all(x.isdigit() or x=='.' for x in str(host).split('.')):
        return _orig(host,port,family,type,proto,flags)
    out=[]
    for ip in dns_a(host):
        out.extend(_orig(ip,port,socket.AF_INET,type,proto,flags))
    return out
socket.getaddrinfo=patched
if __name__=='__main__':
    url=sys.argv[1]; out=sys.argv[2] if len(sys.argv)>2 else None
    with urllib.request.urlopen(url,timeout=60) as r:
        data=r.read()
    if out: open(out,'wb').write(data)
    else: sys.stdout.buffer.write(data)
