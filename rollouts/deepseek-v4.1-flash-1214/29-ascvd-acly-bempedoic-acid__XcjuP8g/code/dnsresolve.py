#!/usr/bin/env python3
import sys, socket, struct, random

def qname(name):
    return b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'

def skipname(data, off):
    while data[off]:
        if data[off] & 0xC0 == 0xC0: return off+2
        off += 1 + data[off]
    return off+1

def resolve(name):
    tid=random.randrange(65536); pkt=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)+qname(name)+struct.pack('!HH',1,1)
    for server in ['1.1.1.1','8.8.8.8']:
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(3)
        try: s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
        except Exception: continue
        if len(data)<12: continue
        _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
        for _ in range(qd): off=skipname(data,off)+4
        out=[]
        for _ in range(an):
            off=skipname(data,off); typ,cls,ttl,rdl=struct.unpack('!HHIH',data[off:off+10]); off+=10
            rdata=data[off:off+rdl]; off+=rdl
            if typ==1 and rdl==4: out.append(socket.inet_ntoa(rdata))
        if out: return out
    return []
if __name__=='__main__':
    print(' '.join(resolve(sys.argv[1])))
