"""Small network helper: this container's libc resolver is empty, so resolve via public DNS."""
import socket, struct, random, functools, requests, time

_DNS = '8.8.8.8'
_cache = {}

def _dns_query(name, server=_DNS):
    tid = random.randrange(65536)
    pkt = struct.pack('>HHHHHH', tid, 0x0100, 1, 0, 0, 0)
    for p in name.rstrip('.').split('.'):
        pkt += bytes([len(p)]) + p.encode()
    pkt += b'\0' + struct.pack('>HH', 1, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(8)
    s.sendto(pkt, (server, 53))
    d, _ = s.recvfrom(65535)
    s.close()
    # parse answers, including compressed names
    off = 12
    while d[off] != 0:
        off += 1 + d[off]
    off += 5
    ans = int.from_bytes(d[6:8], 'big')
    out = []
    for _ in range(ans):
        while True:
            l = d[off]
            if l & 0xc0 == 0xc0:
                off += 2
                break
            off += 1 + l
            if l == 0:
                break
        typ, cls, ttl, rdlen = struct.unpack('>HHIH', d[off:off+10])
        off += 10
        if typ == 1 and rdlen == 4:
            out.append(socket.inet_ntoa(d[off:off+4]))
        off += rdlen
    return out

def resolve(host):
    if host in ('localhost', '127.0.0.1'):
        return [host]
    if host not in _cache:
        _cache[host] = _dns_query(host)
    return _cache[host]

_orig_getaddrinfo = socket.getaddrinfo
def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        ips = resolve(host)
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    res = []
    for ip in ips:
        try:
            res.extend(_orig_getaddrinfo(ip, port, family, type, proto, flags))
        except Exception:
            pass
    return res
socket.getaddrinfo = _getaddrinfo

def get(url, **kw):
    kw.setdefault('timeout', 120)
    for attempt in range(5):
        try:
            r = requests.get(url, **kw)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 + attempt * 3)
                continue
            return r
        except Exception as e:
            if attempt == 4:
                raise
            time.sleep(2 + attempt * 3)

if __name__ == '__main__':
    import sys
    for u in sys.argv[1:]:
        r = get(u)
        print(r.status_code, len(r.content), u)
