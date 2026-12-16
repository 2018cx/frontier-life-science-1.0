"""Container workaround: system DNS is broken; resolve external A records via 8.8.8.8."""
import socket, struct, random, ipaddress
_cache={}
def _encode(name):
    return b''.join(bytes([len(p)])+p.encode() for p in name.rstrip('.').split('.'))+b'\0'
def _resolve(name, server='8.8.8.8', timeout=5):
    if name in _cache: return _cache[name]
    qid=random.randrange(65536)
    packet=struct.pack('!HHHHHH',qid,0x0100,1,0,0,0)+_encode(name)+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(packet,(server,53)); data,_=s.recvfrom(65535)
    rid,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',data[:12])
    if rid != qid: raise OSError('DNS transaction ID mismatch')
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
        typ,cls,ttl,rdlen=struct.unpack('!HHIH',data[pos:pos+10]); pos += 10
        rdata=data[pos:pos+rdlen]; pos += rdlen
        if typ==1 and rdlen==4: out.append(socket.inet_ntoa(rdata))
    if not out: raise socket.gaierror(socket.EAI_NONAME, 'DNS A lookup failed')
    _cache[name]=out
    return out
_old_getaddrinfo=socket.getaddrinfo
def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        ipaddress.ip_address(host)
        return _old_getaddrinfo(host,port,family,type,proto,flags)
    except ValueError:
        if host in ('localhost','127.0.0.1','::1') or host.endswith('.local'):
            return _old_getaddrinfo(host,port,family,type,proto,flags)
    addrs=_resolve(host)
    results=[]
    for a in addrs:
        results.extend(_old_getaddrinfo(a,port,socket.AF_INET,type,proto,flags))
    return results
socket.getaddrinfo=_getaddrinfo
