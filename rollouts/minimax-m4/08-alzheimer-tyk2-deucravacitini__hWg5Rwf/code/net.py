"""Network helper: system resolver is unavailable in this container, so use UDP DNS."""
import socket, struct, random, functools, time
_SERVERS=[('8.8.8.8',53),('1.1.1.1',53)]
def _query(name, qtype=1):
    ident=random.randrange(65536)
    q=struct.pack('!HHHHHH',ident,0x0100,1,0,0,0)
    for lab in name.rstrip('.').split('.'):
        q += bytes([len(lab)])+lab.encode()
    q += b'\0'+struct.pack('!HH',qtype,1)
    for server in _SERVERS:
        s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(4)
        try:
            s.sendto(q,server); d,_=s.recvfrom(65535)
            if len(d)<12 or d[:2]!=struct.pack('!H',ident): continue
            # parse answers, skipping question
            n=12; qd=struct.unpack('!H',d[4:6])[0]
            for _ in range(qd):
                while d[n]!=0: n+=1+d[n]
                n+=5
            an=struct.unpack('!H',d[6:8])[0]; out=[]
            for _ in range(an):
                while True:
                    l=d[n]
                    if l & 0xc0 == 0xc0: n+=2; break
                    n+=1+l
                    if l==0: break
                typ,cls,ttl,rdlen=struct.unpack('!HHIH',d[n:n+10]); n+=10
                r=d[n:n+rdlen]; n+=rdlen
                if typ==1 and rdlen==4: out.append(socket.inet_ntoa(r))
                elif typ==28 and rdlen==16: out.append(socket.inet_ntop(socket.AF_INET6,r))
            if out: return out
        except Exception: pass
        finally: s.close()
    raise socket.gaierror(socket.EAI_NONAME,'DNS query failed '+name)
def resolve(host):
    try: return socket.inet_aton(host) and [host]
    except Exception: pass
    return _query(host)
def install():
    old=socket.getaddrinfo
    @functools.wraps(old)
    def gai(host,port,family=0,type=0,proto=0,flags=0):
        if isinstance(host,bytes): host=host.decode()
        try:
            ips=resolve(host)
        except Exception:
            return old(host,port,family,type,proto,flags)
        res=[]
        for ip in ips:
            af=socket.AF_INET6 if ':' in ip else socket.AF_INET
            if family not in (0,af): continue
            sockaddr=(ip,port,0,0) if af==socket.AF_INET6 else (ip,port)
            res.append((af,type or socket.SOCK_STREAM,proto or 0,'',sockaddr))
        return res or old(host,port,family,type,proto,flags)
    socket.getaddrinfo=gai
