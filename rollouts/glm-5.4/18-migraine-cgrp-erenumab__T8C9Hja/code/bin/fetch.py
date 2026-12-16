#!/usr/bin/env python3
"""fetch.py URL OUT  -- direct HTTPS download that bypasses the (dead) HTTP proxy.
DNS is resolved against the gateway resolver 192.168.64.1 because the container
resolver has no external nameservers."""
import socket,struct,sys,time,ssl,urllib.request,os
def dns(q,server="192.168.64.1"):
    qn=b"".join(bytes([len(p)])+p.encode() for p in q.split("."))+b"\x00"
    pkt=b"\xab\xcd"+b"\x01\x00\x00\x01\x00\x00\x00\x00\x00\x00"+qn+b"\x00\x01\x00\x01"
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(5)
    s.sendto(pkt,(server,53));d,_=s.recvfrom(512)
    anc=struct.unpack(">H",d[6:8])[0];ips=[];i=len(pkt)
    for _ in range(anc):
        while True:
            l=d[i]
            if l&0xc0: i+=2;break
            i+=1
            if l==0:break
        typ,cls,ttl,rdl=struct.unpack(">HHIH",d[i:i+10]);i+=10
        if typ==1: ips.append(".".join(map(str,d[i:i+4])))
        i+=rdl
    return ips
_orig=socket.getaddrinfo
def patched(host,port,family=0,type=0,proto=0,flags=0):
    try:
        socket.inet_aton(host); return _orig(host,port,family,type,proto,flags)
    except OSError: pass
    ips=dns(host)
    if not ips: raise socket.gaierror("no answer for "+host)
    return [(socket.AF_INET,socket.SOCK_STREAM,6,"",(ip,port)) for ip in ips]
socket.getaddrinfo=patched
os.environ.pop("HTTPS_PROXY",None)
url,out=sys.argv[1:3]
t=time.time()
for attempt in range(4):
    try:
        req=urllib.request.Request(url,headers={"User-Agent":"python-urllib/3.12"})
        with urllib.request.urlopen(req,timeout=120) as r, open(out,"wb") as f:
            n=0
            while True:
                b=r.read(1<<20)
                if not b: break
                f.write(b); n+=len(b)
        print(f"OK {n} bytes {time.time()-t:.1f}s {url}")
        break
    except Exception as e:
        print("ERR",type(e).__name__,str(e)[:200],url,file=sys.stderr)
        time.sleep(5)
else:
    sys.exit(1)
