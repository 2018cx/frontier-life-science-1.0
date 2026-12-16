#!/usr/bin/env python3
"""Minimal DNS A resolver using a caller-selected nameserver; prints addresses."""
import random, socket, struct, sys

def encode(name):
    return b''.join(bytes([len(p)]) + p.encode() for p in name.rstrip('.').split('.')) + b'\0'

def resolve(name, server='8.8.8.8', timeout=8):
    qid=random.randrange(65536)
    packet=struct.pack('!HHHHHH',qid,0x0100,1,0,0,0)+encode(name)+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(packet,(server,53)); data,_=s.recvfrom(65535)
    rid,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); assert rid==qid
    pos=12
    for _ in range(qd):
        while data[pos]: pos += data[pos]+1
        pos += 5
    out=[]
    for _ in range(an):
        if data[pos] & 0xc0 == 0xc0: pos += 2
        else:
            while data[pos]: pos += data[pos]+1
            pos += 1
        typ,cls,ttl,rdlen=struct.unpack('!HHIH',data[pos:pos+10]); pos+=10
        rdata=data[pos:pos+rdlen]; pos+=rdlen
        if typ==1 and rdlen==4: out.append(socket.inet_ntoa(rdata))
    return out
if __name__=='__main__':
    for n in sys.argv[1:]: print(n, *resolve(n))
