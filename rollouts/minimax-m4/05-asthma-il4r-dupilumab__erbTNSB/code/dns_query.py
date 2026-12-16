#!/usr/bin/env python3
"""Minimal DNS-over-TCP query, used because this container's resolver has no upstream."""
import socket, struct, sys, random

def enc(name):
    return b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'

def query(server, name, qtype=1, timeout=8):
    ident=random.randrange(65536)
    msg=struct.pack('>HHHHHH',ident,0x0100,1,0,0,0)+enc(name)+struct.pack('>HH',qtype,1)
    s=socket.create_connection((server,53),timeout)
    s.settimeout(timeout); s.sendall(struct.pack('>H',len(msg))+msg)
    n=struct.unpack('>H',s.recv(2))[0]
    data=b''
    while len(data)<n: data+=s.recv(n-len(data))
    s.close()
    return decode(data, ident)

def name_at(data, off):
    labels=[]; jumped=False; start=off
    while True:
        l=data[off]
        if l==0:
            off+=1; break
        if l & 0xc0 == 0xc0:
            ptr=((l&0x3f)<<8)|data[off+1]
            if not jumped: start=off+2
            jumped=True; off=ptr; continue
        labels.append(data[off+1:off+1+l].decode()); off+=1+l
    return '.'.join(labels), (start if jumped else off)

def decode(data, ident):
    rid,flags,qd,an,ns,ar=struct.unpack('>HHHHHH',data[:12]); off=12
    for _ in range(qd):
        _,off=name_at(data,off); off+=4
    answers=[]
    for _ in range(an):
        n,off=name_at(data,off); typ,cls,ttl,rdl=struct.unpack('>HHIH',data[off:off+10]); off+=10
        rd=data[off:off+rdl]; ro=off; off+=rdl
        if typ==1 and rdl==4: val='.'.join(map(str,rd))
        elif typ==28 and rdl==16: val=':'.join(f'{rd[i:i+2].hex()}' for i in range(0,16,2))
        elif typ in (5,2,12): val=name_at(data,ro)[0]
        elif typ==16:
            p=ro; vals=[]
            while p<ro+rdl: l=data[p]; vals.append(rd[p+1:p+1+l].decode(errors='replace')); p+=1+l
            val='; '.join(vals)
        else: val=rd.hex()
        answers.append((n,typ,ttl,val))
    return {'id':rid,'rcode':flags&15,'answers':answers}

if __name__=='__main__':
    server=sys.argv[1]; name=sys.argv[2]; qtype=int(sys.argv[3]) if len(sys.argv)>3 else 1
    try: print(query(server,name,qtype))
    except Exception as e: print(type(e).__name__,e)
