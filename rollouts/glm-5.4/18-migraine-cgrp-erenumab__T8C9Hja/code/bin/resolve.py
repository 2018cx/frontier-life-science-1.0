#!/usr/bin/env python3
import socket,struct,sys
def dns(q,server="192.168.64.1"):
    qn=b"".join(bytes([len(p)])+p.encode() for p in q.split("."))+b"\x00"
    pkt=b"\xab\xcd\x01\x00\x00\x01\x00\x00\x00\x00\x00\x00"+qn+b"\x00\x01\x00\x01"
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
print(dns(sys.argv[1])[0])
