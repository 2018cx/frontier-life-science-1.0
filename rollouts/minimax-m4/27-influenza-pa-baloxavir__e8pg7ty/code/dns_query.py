#!/usr/bin/env python3
"""Minimal DNS A/AAAA query over UDP; used because container resolver has no upstream."""
import random, socket, struct, sys

def encode_name(name):
    return b''.join(bytes([len(x)]) + x.encode() for x in name.rstrip('.').split('.')) + b'\0'

def query(name, server='8.8.8.8', qtype=1, timeout=4):
    ident=random.randrange(65536)
    packet=struct.pack('!HHHHHH', ident, 0x0100, 1,0,0,0)+encode_name(name)+struct.pack('!HH',qtype,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(packet,(server,53)); data,_=s.recvfrom(65535)
    assert struct.unpack('!H',data[:2])[0]==ident
    flags,qd,an,ns,ar=struct.unpack('!HHHHH',data[2:12]); off=12
    for _ in range(qd):
        while data[off]: off += data[off]+1
        off += 5
    out=[]
    for _ in range(an):
        if data[off] & 0xc0 == 0xc0: off += 2
        else:
            while data[off]: off += data[off]+1
            off += 1
        typ,cls,ttl,rdlen=struct.unpack('!HHIH',data[off:off+10]); off+=10
        rd=data[off:off+rdlen]
        if typ==1 and rdlen==4: out.append(socket.inet_ntop(socket.AF_INET,rd))
        if typ==28 and rdlen==16: out.append(socket.inet_ntop(socket.AF_INET6,rd))
        off += rdlen
    return out

if __name__=='__main__':
    for n in sys.argv[1:]:
        print(n, *query(n))
