#!/usr/bin/env python3
"""Download an HTTPS file through parallel byte ranges with normal TLS/SNI validation.
Uses the container's reachable DNS resolver because libc resolution is unavailable.
"""
import argparse, concurrent.futures, http.client, os, socket, struct, random, ssl, sys, time
from urllib.parse import urlsplit
from dns_resolve import resolve
class FixedHTTPSConnection(http.client.HTTPSConnection):
    def __init__(self, host, port, ip, timeout=20, context=None):
        super().__init__(host,port,timeout=timeout,context=context); self.ip=ip
    def connect(self):
        sock=socket.create_connection((self.ip,self.port),self.timeout)
        self.sock=self._context.wrap_socket(sock,server_hostname=self.host)
def conn(url,timeout):
    u=urlsplit(url); ip=resolve(u.hostname)[-1]
    return FixedHTTPSConnection(u.hostname,u.port or 443,ip,timeout,ssl.create_default_context())
def head(url):
    c=conn(url,15); c.request('HEAD',urlsplit(url).path+('?' + urlsplit(url).query if urlsplit(url).query else '')); r=c.getresponse(); h=dict((k.lower(),v) for k,v in r.getheaders()); r.read(); c.close(); return h
def getrange(url,path,start,end,timeout=60):
    for attempt in range(4):
        try:
            c=conn(url,timeout); c.request('GET',urlsplit(url).path+('?' + urlsplit(url).query if urlsplit(url).query else ''),headers={'Range':f'bytes={start}-{end}'})
            r=c.getresponse(); data=r.read()
            if r.status!=206 or len(data)!=end-start+1: raise RuntimeError((r.status,len(data),end-start+1))
            break
        except Exception:
            if attempt==3: raise
            time.sleep(2**attempt)
    with open(path,'wb') as f:f.write(data)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('url');ap.add_argument('out');ap.add_argument('-n',type=int,default=12);a=ap.parse_args()
    h=head(a.url); size=int(h['content-length']);
    if size<=2_000_000 or a.n<=1:
        c=conn(a.url,120); c.request('GET',urlsplit(a.url).path);r=c.getresponse();data=r.read();
        if r.status!=200:raise RuntimeError(r.status)
        open(a.out,'wb').write(data); return
    os.makedirs(os.path.dirname(os.path.abspath(a.out)),exist_ok=True)
    blocks=[]; step=(size+a.n-1)//a.n
    for i,s in enumerate(range(0,size,step)):
        e=min(size-1,s+step-1); p=f'{a.out}.part{i}'; blocks.append((p,s,e))
    def one(x):getrange(a.url,*x);return x[0]
    with concurrent.futures.ThreadPoolExecutor(max_workers=a.n) as ex:list(ex.map(one,blocks))
    with open(a.out,'wb') as out:
        for p,s,e in blocks:
            with open(p,'rb') as f:
                while True:
                    b=f.read(4*1024*1024)
                    if not b:break
                    out.write(b)
            os.remove(p)
    assert os.path.getsize(a.out)==size,(os.path.getsize(a.out),size)
if __name__=='__main__': main()
