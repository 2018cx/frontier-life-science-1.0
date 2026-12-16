import ctypes, socket, struct, random, os, sys
# Resolve with public DNS, install temporary libc resolver mapping and monkeypatch socket for Python/requests.
SERVERS=['8.8.8.8','1.1.1.1','192.168.64.1']
def _query_raw(server, name, qtype=1):
    tid=random.randrange(65536)
    hdr=struct.pack('!HHHHHH',tid,0x0100,1,0,0,0)
    q=b''.join(bytes([len(x)])+x.encode() for x in name.rstrip('.').split('.'))+b'\0'
    pkt=hdr+q+struct.pack('!HH',qtype,1)
    s=socket.socket(socket.AF_INET,socket.SOCK_DGRAM); s.settimeout(2)
    try:
      s.sendto(pkt,(server,53)); data,_=s.recvfrom(4096)
    finally: s.close()
    return data

def _parse_answers(data):
    qd,an,ns,ar=struct.unpack('!HHHH',data[4:12]); off=12; out=[]
    for _ in range(qd):
      while data[off] and (data[off]&0xc0)!=0xc0: off+=data[off]+1
      off += (2 if data[off]&0xc0==0xc0 else 1)+4
    def name_at(off):
      jumps=0
      while True:
        l=data[off]
        if l==0: return off+1
        if l&0xc0==0xc0: return off+2
        off+=l+1
    for _ in range(an+ns+ar):
      off=name_at(off); typ,cls,ttl,rdl=struct.unpack('!HHIH',data[off:off+10]); off+=10
      rdata=data[off:off+rdl]
      if typ==1 and cls==1 and rdl==4: out.append((typ,socket.inet_ntoa(rdata)))
      elif typ==5: # CNAME compressed manually
        p=rdata; 
        if p[0]&0xc0==0xc0: pos=((p[0]&0x3f)<<8)|p[1]; parts=[]; jump=0
        else: pos=off; parts=[]
        # simply let system resolve after cname by extracting text
        vals=[]; end=False
        while not end:
          l=data[pos]
          if l==0: break
          if l&0xc0==0xc0:
            ptr=((l&0x3f)<<8)|data[pos+1]; pos=ptr
          else:
            vals.append(data[pos+1:pos+1+l].decode(errors='ignore')); pos+=1+l
        out.append((typ,'.'.join(vals)))
      off+=rdl
    return out

_magic = {}
def _resolve(host):
    if host in _magic: return _magic[host]
    try: return socket.getaddrinfo(host,None,socket.AF_INET)
    except: pass
    for srv in SERVERS:
      try:
        ans=_parse_answers(_query_raw(srv,host,1))
        for typ,val in ans:
          if typ==1:
            _magic[host]=val; host_ip=val; return [(2,1,6,'',(host_ip,0))]
          if typ==5:
            r=_resolve(val)
            if r: _magic[host]=r[0][4][0]; return r
      except Exception: pass
    raise socket.gaierror(-3, 'Temporary failure in name resolution')
_orig_getaddrinfo=socket.getaddrinfo
def _gai(host,port,*args,**kwargs):
    if host in _magic:
      return _orig_getaddrinfo(_magic[host],port,*args,**kwargs)
    try:
      return _orig_getaddrinfo(host,port,*args,**kwargs)
    except socket.gaierror:
      try: _resolve(host)
      except socket.gaierror: raise
      return _orig_getaddrinfo(_magic[host],port,*args,**kwargs)
socket.getaddrinfo=_gai
# Patch create_connection too because it may pass original hostname to getaddrinfo lambda and patched handles after resolve
_orig_cc=socket.create_connection
def cc(address,*a,**kw):
    host,port=address
    try: ip=_resolve(host)[0][4][0]
    except Exception: ip=host
    return _orig_cc((ip,port),*a,**kw)
socket.create_connection=cc

