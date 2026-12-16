#!/usr/bin/env python3
"""Network fetch helper using the workspace host DNS server (public data only).
Usage: netfetch.py URL OUTPUT [--timeout SEC]
"""
import socket, struct, random, sys, time
from pathlib import Path
import requests

DNS_SERVERS = [('192.168.64.1', 53), ('8.8.8.8', 53), ('1.1.1.1', 53)]

def _skip_name(buf, off):
    while True:
        n = buf[off]
        if n == 0:
            return off + 1
        if (n & 0xc0) == 0xc0:
            return off + 2
        off += n + 1

def resolve(name, qtype=1, timeout=2.0):
    tid = random.randrange(65536)
    qname = b''.join(bytes([len(x)]) + x.encode('ascii') for x in name.rstrip('.').split('.')) + b'\0'
    msg = struct.pack('!HHHHHH', tid, 0x0100, 1, 0, 0, 0) + qname + struct.pack('!HH', qtype, 1)
    for server, port in DNS_SERVERS:
        sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        sock.settimeout(timeout)
        try:
            sock.sendto(msg, (server, port))
            buf, _ = sock.recvfrom(65535)
        except OSError:
            continue
        finally:
            sock.close()
        if len(buf) < 12 or struct.unpack('!H', buf[:2])[0] != tid:
            continue
        _, flags, qd, an, ns, ar = struct.unpack('!HHHHHH', buf[:12])
        if flags & 0xf:
            continue
        off = 12
        for _ in range(qd):
            off = _skip_name(buf, off) + 4
        out = []
        for _ in range(an + ns + ar):
            off = _skip_name(buf, off)
            rtype, rclass, ttl, rdlen = struct.unpack('!HHIH', buf[off:off+10])
            off += 10
            rdata = buf[off:off+rdlen]
            off += rdlen
            if rtype == 1 and rclass == 1 and rdlen == 4:
                out.append(socket.inet_ntop(socket.AF_INET, rdata))
        if out:
            return out
    raise OSError(f'Could not resolve {name}')

_orig_getaddrinfo = socket.getaddrinfo
def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    # Preserve localhost and literal IPs; resolve external public names via our helper.
    try:
        socket.inet_pton(socket.AF_INET, host)
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    except OSError:
        pass
    if host in ('localhost',) or host.endswith('.local'):
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    ips = resolve(host)
    return [(socket.AF_INET, socket.SOCK_STREAM if type in (0, socket.SOCK_STREAM) else socket.SOCK_DGRAM,
             proto or (6 if type == socket.SOCK_STREAM else 17), '', (ip, int(port))) for ip in ips]

socket.getaddrinfo = getaddrinfo

def fetch(url, out=None, timeout=60, headers=None):
    r = requests.get(url, timeout=timeout, headers=headers or {'User-Agent':'Mozilla/5.0 scientific-data-reanalysis'})
    r.raise_for_status()
    if out:
        p = Path(out); p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(r.content)
        return len(r.content), r.headers
    return r

if __name__ == '__main__':
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    url, out = sys.argv[1:3]
    timeout = float(sys.argv[sys.argv.index('--timeout')+1]) if '--timeout' in sys.argv else 60
    n, h = fetch(url, out, timeout=timeout)
    print(f'fetched {n} bytes from {url} to {out}')
