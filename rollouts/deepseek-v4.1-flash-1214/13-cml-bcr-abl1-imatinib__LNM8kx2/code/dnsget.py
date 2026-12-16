import socket,struct,random
NS=('192.168.64.1',53)

def _name(data,off):
    labels=[]; end=None; seen=set()
    while True:
        if off in seen: raise ValueError('compression loop')
        seen.add(off)
        n=data[off]
        if n<192:
            off+=1
            if n==0: break
            labels.append(data[off:off+n].decode()); off+=n
        else:
            ptr=((n&63)<<8)|data[off+1]
            if end is None:end=off+2
            off=ptr
    return '.'.join(labels), (end if end is not None else off)

def resolve(name,qtype=1,depth=0):
    qid=random.randrange(65536)
    q=struct.pack('!HHHHHH',qid,0x0100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',qtype,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(3); s.sendto(q,NS); d,_=s.recvfrom(4096)
    _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',d[:12]);
    if flags&15 !=0: raise RuntimeError('dns rcpt '+str(flags&15))
    off=12
    answers=[]
    for _ in range(qd):
        _,off=_name(d,off); off+=4
    for _ in range(an):
        nm,off=_name(d,off); typ,cls,ttl,ln=struct.unpack('!HHIH',d[off:off+10]); off+=10; r=off; off+=ln
        if typ==1 and ln==4: answers.append((nm,socket.inet_ntoa(d[r:r+4])))
        elif typ==5: answers.append((nm,'CNAME',_name(d,r)[0]))
        elif typ==28 and ln==16: answers.append((nm,'AAAA',':'+d[r:r+ln].hex()))
    ips=[x[1] for x in answers if len(x)==2 and x[0].lower()==name.lower()]
    if not ips:
        cn=[x[2] for x in answers if len(x)==3 and x[1]=='CNAME']
        if cn and depth<5: return resolve(cn[-1],qtype,depth+1)
        raise RuntimeError((name,answers))
    return ips

if __name__=='__main__':
 import sys
 for x in sys.argv[1:]: print(x,resolve(x))
