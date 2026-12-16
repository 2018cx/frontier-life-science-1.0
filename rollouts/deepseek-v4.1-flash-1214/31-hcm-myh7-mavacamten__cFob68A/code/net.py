"""Network shim and download helpers for the analysis container.

The container has no configured external nameserver, so resolve A records
against 8.8.8.8 over UDP and feed them to Python's socket layer.
"""
import os, socket, struct, random

def _dns_a(host, timeout=3):
    last = None
    for server in ('8.8.8.8', '1.1.1.1', '9.9.9.9'):
        for _attempt in range(2):
            tid = random.randrange(65536)
            qname = b''.join(bytes([len(x)]) + x.encode('ascii') for x in host.rstrip('.').split('.')) + b'\0'
            pkt = struct.pack('!HHHHHH', tid, 0x0100, 1, 0, 0, 0) + qname + struct.pack('!HH', 1, 1)
            s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
            s.settimeout(timeout)
            try:
                s.sendto(pkt, (server, 53))
                data, _ = s.recvfrom(4096)
                if len(data) >= 12 and struct.unpack('!H', data[:2])[0] == tid:
                    break
                data = None
            except OSError as exc:
                last = exc
                data = None
            finally:
                s.close()
            if data is not None:
                break
        else:
            continue
        if data is None:
            continue
        break
    if data is None:
        raise last or OSError('DNS lookup failed')
    _, _, _, an, _, _ = struct.unpack('!HHHHHH', data[:12])
    off = 12
    while data[off]:
        off += data[off] + 1
    off += 5
    out = []
    for _ in range(an):
        if data[off] & 0xc0 == 0xc0:
            off += 2
        else:
            while data[off]:
                off += data[off] + 1
            off += 1
        typ, _, _, rdlen = struct.unpack('!HHIH', data[off:off+10])
        off += 10
        rdata = data[off:off+rdlen]
        off += rdlen
        if typ == 1 and rdlen == 4:
            out.append(socket.inet_ntoa(rdata))
    return out

_orig_getaddrinfo = socket.getaddrinfo
_cache = {}
def _patched_getaddrinfo(host, port, family=0, socktype=0, proto=0, flags=0):
    try:
        key = host.decode('ascii') if isinstance(host, bytes) else host
    except Exception:
        return _orig_getaddrinfo(host, port, family, socktype, proto, flags)
    try:
        ips = _cache[key]
    except KeyError:
        try:
            ips = _dns_a(key)
            _cache[key] = ips
        except Exception:
            return _orig_getaddrinfo(host, port, family, socktype, proto, flags)
        if not ips:
            return _orig_getaddrinfo(host, port, family, socktype, proto, flags)
    return [(socket.AF_INET, socket.SOCK_STREAM, 6, '', (ip, port)) for ip in ips]

socket.getaddrinfo = _patched_getaddrinfo

import requests

def get(url, **kwargs):
    kwargs.setdefault('timeout', 90)
    return requests.get(url, **kwargs)

def download(url, path, chunk=1<<20, force=False):
    path = os.fspath(path)
    if os.path.exists(path) and os.path.getsize(path) > 0 and not force:
        return path
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    tmp = path + '.part'
    with get(url, stream=True, timeout=(30, 180)) as r:
        r.raise_for_status()
        with open(tmp, 'wb') as f:
            for block in r.iter_content(chunk):
                if block:
                    f.write(block)
    os.replace(tmp, path)
    return path
