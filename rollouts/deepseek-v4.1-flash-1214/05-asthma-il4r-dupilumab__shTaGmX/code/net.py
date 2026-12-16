import socket,struct,random,time
_orig=socket.getaddrinfo
_cache={}
def dns4(name):
    now=time.time()
    if name in _cache and now-_cache[name][0]<300:return _cache[name][1]
    qid=random.randrange(65536); q=struct.pack('!HHHHHH',qid,0x100,1,0,0,0)+b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'+struct.pack('!HH',1,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM);s.settimeout(5)
    for server in ['8.8.8.8','1.1.1.1']:
      try:
       s.sendto(q,(server,53));d,_=s.recvfrom(8192)
       if d[:2]!=struct.pack('!H',qid) or struct.unpack('!H',d[2:4])[0]&3:continue
       an=struct.unpack('!H',d[6:8])[0];off=12
       def skip(off):
        while True:
         n=d[off]
         if n==0:return off+1
         if n&0xc0==0xc0:return off+2
         off+=n+1
       for _ in range(struct.unpack('!H',d[4:6])[0]):off=skip(off)+4
       ips=[]
       for _ in range(an):
        off=skip(off);typ,cls,ttl,ln=struct.unpack('!HHIH',d[off:off+10]);off+=10
        if typ==1 and ln==4:ips.append(socket.inet_ntoa(d[off:off+4]))
        off+=ln
       if ips:_cache[name]=(now,ips);return ips
      except Exception:pass
    raise socket.gaierror('DNS lookup failed for '+name)
def patched(host,port,family=0,type=0,proto=0,flags=0):
    try:
      if isinstance(host,str) and not host.replace('.','').isdigit() and host not in ('localhost',):
       return [(socket.AF_INET,socket.SOCK_STREAM if type in (0,socket.SOCK_STREAM) else type,proto,'',(ip,port)) for ip in dns4(host)]
    except Exception:return []
    return _orig(host,port,family,type,proto,flags)
socket.getaddrinfo=patched
