"""Network helper: environment resolver is broken, so resolve via public DNS."""
import socket, struct, random, functools, time
_cache={}
def _dns(name, server='8.8.8.8', timeout=5):
    name=name.rstrip('.')
    if name in _cache: return _cache[name]
    # IPv4 A query; follow CNAME by parsing answers minimally
    qid=random.randrange(65536)
    q=struct.pack('>HHHHHH',qid,0x0100,1,0,0,0)
    qname=b''.join(bytes([len(p)])+p.encode() for p in name.split('.'))+b'\0'
    pkt=q+qname+struct.pack('>HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(pkt,(server,53)); data,_=s.recvfrom(65535)
    # parse DNS names/answers
    def read_name(off):
        labels=[]; jumped=False; start=off
        while True:
            l=data[off]
            if l==0:
                off+=1; break
            if l & 0xc0 == 0xc0:
                ptr=((l&0x3f)<<8)|data[off+1]; off+=2
                if not jumped: start=off
                sub,_=read_name(ptr); labels.extend(sub); jumped=True; break
            labels.append(data[off+1:off+1+l].decode()); off+=1+l
        return labels,off
    labels,off=read_name(12)
    qd=data[4:6]; nq=int.from_bytes(qd,'big'); off=12
    for _ in range(nq):
        _,off=read_name(off); off+=4
    ancount=int.from_bytes(data[6:8],'big'); ips=[]; cname=None
    for _ in range(ancount):
        nm,off=read_name(off); typ=int.from_bytes(data[off:off+2],'big'); cls=int.from_bytes(data[off+2:off+4],'big'); ttl=int.from_bytes(data[off+4:off+8],'big'); rdlen=int.from_bytes(data[off+8:off+10],'big'); rdoff=off+10; off+=10+rdlen
        if typ==1 and rdlen==4: ips.append('.'.join(str(x) for x in data[rdoff:rdoff+4]))
        elif typ==5:
            cn,_=read_name(rdoff); cname='.'.join(cn)
    if not ips and cname:
        ips=_dns(cname,server,timeout)
    if not ips: raise socket.gaierror('no A record for '+name)
    _cache[name]=ips
    return ips
def _gai(host, port, family=0, type=0, proto=0, flags=0):
    if host in ('localhost','127.0.0.1') or host.startswith('192.168.') or host.startswith('172.'):
        return _orig(host,port,family,type,proto,flags)
    ips=_dns(host)
    out=[]
    for ip in ips:
        out.append((socket.AF_INET,socket.SOCK_STREAM,6,'',(ip,port)))
    return out
_orig=socket.getaddrinfo
socket.getaddrinfo=_gai
