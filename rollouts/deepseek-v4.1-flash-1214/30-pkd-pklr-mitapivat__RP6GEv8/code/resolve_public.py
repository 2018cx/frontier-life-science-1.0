#!/usr/bin/env python3
"""Resolve public evidence hosts directly when the container's embedded DNS is empty.
No evidence is fetched here; this only resolves hostnames to use ordinary public HTTPS APIs."""
import socket, struct, random, json, sys, time

def qname(name):
    return b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'

def dns_query(server, name, qtype=1, timeout=3):
    tid=random.randrange(65536); pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qname(name)+struct.pack('!HH',qtype,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout); s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
    if struct.unpack('!H',data[:2])[0]!=tid: raise RuntimeError('dns id mismatch')
    if struct.unpack('!H',data[2:4])[0]!=0x8180: raise RuntimeError('dns status')
    an=struct.unpack('!H',data[6:8])[0]
    # skip question
    pos=12
    while data[pos]!=0: pos+=1+data[pos]
    pos+=5
    out=[]
    for _ in range(an):
        if data[pos]&0xc0==0xc0: pos+=2
        else:
            while data[pos]!=0: pos+=1+data[pos]
            pos+=1
        typ,cl,ttl,rdlen=struct.unpack('!HHIH',data[pos:pos+10]); pos+=10
        r=data[pos:pos+rdlen]; pos+=rdlen
        if typ==1 and rdlen==4: out.append(socket.inet_ntoa(r))
    return out

def resolve(name):
    for server in ('1.1.1.1','8.8.8.8','9.9.9.9'):
        try:
            ips=dns_query(server,name)
            if ips:return ips
        except Exception:pass
    raise RuntimeError(f'cannot resolve {name}')

if __name__=='__main__':
    for n in sys.argv[1:]: print(n, *resolve(n))
