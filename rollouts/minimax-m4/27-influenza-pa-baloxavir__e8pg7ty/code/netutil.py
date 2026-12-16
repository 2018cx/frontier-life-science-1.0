"""Requests helper with a raw UDP DNS fallback for this container."""
import socket, sys, os
sys.path.insert(0, os.path.dirname(__file__))
from dns_query import query as dns_query
_cache={}
def _resolve(host):
    if host in _cache: return _cache[host]
    ips=[]
    for server in ('8.8.8.8','1.1.1.1'):
        for qtype in (1,28):
            try:
                for ip in dns_query(host,server,qtype):
                    if ip not in ips: ips.append(ip)
            except Exception:
                pass
        if ips: break
    _cache[host]=ips
    return ips
_orig=socket.getaddrinfo
def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if host in ('localhost','127.0.0.1','::1') or not isinstance(host,str):
        return _orig(host,port,family,type,proto,flags)
    ips=_resolve(host)
    if not ips:
        return _orig(host,port,family,type,proto,flags)
    ans=[]
    for ip in ips:
        fam=socket.AF_INET6 if ':' in ip else socket.AF_INET
        if family not in (0,socket.AF_UNSPEC,fam): continue
        sockaddr=(ip,port,0,0) if fam==socket.AF_INET6 else (ip,port)
        ans.append((fam,type,proto,'',sockaddr))
    ans.sort(key=lambda x: 0 if x[0] == socket.AF_INET else 1)
    return ans
socket.getaddrinfo=getaddrinfo

def get(url, **kw):
    import requests
    kw.setdefault('timeout',60)
    last=None
    for attempt in range(6):
        try:
            r=requests.get(url,**kw)
            r.raise_for_status()
            return r
        except Exception as exc:
            last=exc
            import time
            time.sleep(1.5 * (attempt + 1))
    raise last
