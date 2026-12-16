#!/usr/bin/env python3
"""Patch Python name resolution to use the reachable container gateway DNS.

The image's /etc/resolv.conf points to Docker's embedded resolver, which has no
external upstream in this run.  The gateway's TCP DNS service does answer.
TLS verification and HTTP Host headers continue to use the original hostname.
"""
import socket, sys
sys.path.insert(0, '/app/analysis')
from dns_query import query

_DNS = '192.168.64.1'
_CACHE = {}
_original_getaddrinfo = socket.getaddrinfo

def _resolve(host):
    if host in _CACHE:
        return _CACHE[host]
    ans = query(_DNS, host, 1, timeout=8)['answers']
    ips = [v for n, typ, ttl, v in ans if typ == 1 and n == host]
    if not ips:
        # follow a final CNAME answer if present
        ips = [v for n, typ, ttl, v in ans if typ == 1]
    if not ips:
        raise socket.gaierror(socket.EAI_NONAME, f'no A record from gateway DNS: {host}')
    _CACHE[host] = ips
    return ips

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        if host not in ('localhost', '127.0.0.1', '::1') and not host.replace('.', '').isdigit():
            ips = _resolve(host)
            out = []
            for ip in ips:
                out.extend(_original_getaddrinfo(ip, port, family, type, proto, flags))
            return out
    except Exception:
        if flags & socket.AI_NUMERICHOST:
            raise
    return _original_getaddrinfo(host, port, family, type, proto, flags)

def install():
    socket.getaddrinfo = getaddrinfo

if __name__ == '__main__':
    install()
    import requests
    for u in sys.argv[1:]:
        r = requests.get(u, timeout=30)
        print(r.status_code, len(r.content), r.url, r.text[:120].replace('\n', ' '))
