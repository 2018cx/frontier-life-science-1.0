import socket,struct,random,os,ipaddress,urllib3.util.connection,urllib3.util.timeout

DNS_SERVER=('192.168.64.1',53)
_cache={}

def _skip_name(data, off):
    while True:
        n=data[off]
        if n & 0xc0 == 0xc0: return off+2
        off += 1
        if n == 0: return off
        off += n

def _name(data,off,seen=0):
    parts=[]
    while True:
        n=data[off]
        if n & 0xc0 == 0xc0:
            ptr=((n&0x3f)<<8)|data[off+1]
            sub,_=_name(data,ptr,seen+1); parts.append(sub); return '.'.join(x for x in parts if x),off+2
        off+=1
        if n==0:return '.'.join(parts),off
        parts.append(data[off:off+n].decode('ascii','replace'));off+=n

def resolve(host):
    if host in _cache:return _cache[host]
    try: ipaddress.ip_address(host);return host
    except: pass
    ident=random.randrange(65536)
    q=struct.pack('!HHHHHH',ident,0x0100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in host.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(4);s.sendto(q,DNS_SERVER);d,_=s.recvfrom(4096);s.close()
    if len(d)<12 or struct.unpack('!H',d[:2])[0]!=ident: raise OSError('DNS response mismatch')
    _,flags,qd,an,ns,ar=struct.unpack('!HHHHHH',d[:12])
    if flags & 15: raise OSError(f'DNS error {flags&15} for {host}')
    off=12
    for _ in range(qd): _,off=_name(d,off);off+=4
    ips=[]
    for _ in range(an+ns+ar):
        name,off=_name(d,off); typ,cls,ttl,ln=struct.unpack('!HHIH',d[off:off+10]);off+=10
        if typ==1 and ln==4: ips.append(socket.inet_ntoa(d[off:off+4]))
        off+=ln
    if not ips: raise OSError(f'No A record for {host}')
    _cache[host]=ips[0];return ips[0]

# urllib3/requests uses this function; preserve the hostname for TLS SNI/cert verification.
_orig=urllib3.util.connection.create_connection
def create_connection(address,timeout=socket._GLOBAL_DEFAULT_TIMEOUT,source_address=None,socket_options=None,*args,**kwargs):
    host,port=address
    try: ip=resolve(host)
    except Exception: return _orig(address,timeout,source_address,socket_options,*args,**kwargs)
    return _orig((ip,port),timeout,source_address,socket_options,*args,**kwargs)
urllib3.util.connection.create_connection=create_connection
