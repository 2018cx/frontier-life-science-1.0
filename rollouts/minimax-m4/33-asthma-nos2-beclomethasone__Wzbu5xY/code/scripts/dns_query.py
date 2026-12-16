"""Minimal DNS/UDP resolver used because the container's Docker resolver has no upstream."""
import socket, struct, random

def resolve(name, server='8.8.8.8', qtype=1, timeout=5):
    tid=random.randrange(65536)
    header=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)
    qn=b''.join(bytes([len(x)])+x.encode() for x in name.split('.'))+b'\0'
    packet=header+qn+struct.pack('!HH',qtype,1)
    sock=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); sock.settimeout(timeout)
    sock.sendto(packet,(server,53))
    data,_=sock.recvfrom(65535)
    assert data[:2]==struct.pack('!H',tid)
    _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12]); off=12
    for _ in range(qd):
        while data[off]: off += data[off]+1
        off += 5
    answers=[]; cnames=[]
    for _ in range(an):
        labels=[]
        while True:
            length=data[off]
            if length & 0xc0:
                ptr=struct.unpack('!H',data[off:off+2])[0] & 0x3fff
                # decode compressed name
                p=ptr
                while True:
                    l=data[p]
                    if l & 0xc0:
                        p=struct.unpack('!H',data[p:p+2])[0] & 0x3fff; continue
                    if l==0: break
                    labels.append(data[p+1:p+1+l].decode()); p+=l+1
                off+=2; break
            off+=1
            if length==0: break
            labels.append(data[off:off+length].decode()); off+=length
        typ,cls,ttl,rdl=struct.unpack('!HHIH',data[off:off+10]); off+=10
        rd=data[off:off+rdl]; off+=rdl
        nm='.'.join(labels)
        if typ==1 and rdl==4: answers.append(socket.inet_ntoa(rd))
        elif typ==5: cnames.append(nm)
        elif typ==28 and rdl==16: answers.append(socket.inet_ntop(socket.AF_INET6,rd))
    return {'answers':answers,'cnames':cnames,'flags':flags,'counts':(qd,an,ns,ar)}

if __name__=='__main__':
    import sys,json
    for n in sys.argv[1:]:
        print(n,json.dumps(resolve(n)))
