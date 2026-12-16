#!/usr/bin/env python3
"""GET/POST a public HTTPS URL using an explicit IPv4 from the host DNS server.
Workaround for the container's broken 127.0.0.11 resolver; no request content is altered.
"""
import argparse, random, socket, struct, subprocess, sys, urllib.parse

def dns_a(name, server='192.168.64.1'):
    tid=random.randrange(65536)
    q=b''.join(bytes([len(x)])+x.encode('idna') for x in name.rstrip('.').split('.'))+b'\0'
    pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+q+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4); s.sendto(pkt,(server,53)); d,_=s.recvfrom(4096)
    i=12
    while d[i]: i += d[i]+1
    i += 5
    ans=[]
    i=12
    while d[i]: i += d[i]+1
    i+=5
    while i+12<=len(d):
        if d[i]&0xc0==0xc0: i+=2
        else:
            while d[i]: i+=d[i]+1
            i+=1
        typ,cls,ttl,ln=struct.unpack('!HHIH',d[i:i+10]); i+=10
        if typ==1 and ln==4: ans.append(socket.inet_ntoa(d[i:i+4]))
        i+=ln
    if not ans: raise RuntimeError(f'no A record for {name}')
    return ans[0]

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('url'); ap.add_argument('-o'); ap.add_argument('--data'); ap.add_argument('-H',dest='headers',action='append',default=[])
    a=ap.parse_args(); u=urllib.parse.urlsplit(a.url)
    if u.scheme!='https': raise SystemExit('only https')
    ip=dns_a(u.hostname)
    cmd=['curl','-g','-sS','-L','--max-time','300','--resolve',f'{u.hostname}:443:{ip}','-A','research-analysis/1.0']+sum([['-H',h] for h in a.headers],[])+[a.url]
    if a.data is not None: cmd += ['--data-binary',a.data]
    if a.o: open(a.o,'wb').write(subprocess.check_output(cmd))
    else: sys.stdout.buffer.write(subprocess.check_output(cmd))
if __name__=='__main__': main()
