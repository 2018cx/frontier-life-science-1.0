import socket
from dnsget import resolve
_orig=socket.getaddrinfo
_cache={}
def getaddrinfo(host,port,family=0,type=0,proto=0,flags=0):
    if host in ('localhost','127.0.0.1','::1') or host is None:
        return _orig(host,port,family,type,proto,flags)
    h=host.decode() if isinstance(host,bytes) else host
    ip=_cache.get(h)
    if ip is None:
        ip=resolve(h)[0]; _cache[h]=ip
    return [(socket.AF_INET,type or socket.SOCK_STREAM,proto or socket.IPPROTO_TCP,('',port))] if False else [(socket.AF_INET,socket.SOCK_STREAM,socket.IPPROTO_TCP,'', (ip,port))]
socket.getaddrinfo=getaddrinfo
import requests
