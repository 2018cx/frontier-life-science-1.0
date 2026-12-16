"""Small DNS helper for this environment (system resolver is unavailable)."""
import socket, struct, random, time
from urllib.parse import urlsplit

_DNS_CACHE = {}

def _query(name, qtype=1, server='1.1.1.1', timeout=5):
    ident = random.randrange(0, 65536)
    q = struct.pack('!HHHHHH', ident, 0x0100, 1, 0, 0, 0)
    for part in name.rstrip('.').split('.'):
        q += bytes([len(part)]) + part.encode()
    q += b'\x00' + struct.pack('!HH', qtype, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(timeout)
    try:
        s.sendto(q, (server, 53))
        data, _ = s.recvfrom(4096)
    finally:
        s.close()
    if len(data) < 12:
        return []
    rid, flags, qd, an, ns, ar = struct.unpack('!HHHHHH', data[:12])
    off = 12
    # skip question
    for _ in range(qd):
        while True:
            n = data[off]; off += 1
            if n == 0: break
            off += n
        off += 4
    out = []
    for _ in range(an):
        # name (possibly compressed)
        while True:
            n = data[off]
            if n & 0xc0 == 0xc0:
                off += 2; break
            off += 1
            if n == 0: break
            off += n
        typ, cls, ttl, rdlen = struct.unpack('!HHIH', data[off:off+10]); off += 10
        rdata = data[off:off+rdlen]; off += rdlen
        if typ == 1 and rdlen == 4:
            out.append('.'.join(str(x) for x in rdata))
        elif typ == 28 and rdlen == 16:
            out.append(socket.inet_ntop(socket.AF_INET6, rdata))
    return out

def resolve(name):
    if name in _DNS_CACHE:
        return _DNS_CACHE[name]
    try:
        ips = _query(name, 1) or _query(name, 28)
    except Exception:
        ips = []
    _DNS_CACHE[name] = ips
    return ips

_orig_getaddrinfo = socket.getaddrinfo

def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    except socket.gaierror:
        ips = resolve(host)
        if not ips:
            raise
        out = []
        for ip in ips:
            af = socket.AF_INET6 if ':' in ip else socket.AF_INET
            if family not in (0, af): continue
            out.append((af, type or socket.SOCK_STREAM, proto, '', (ip, port)))
        if not out:
            raise socket.gaierror('no address')
        return out

def install():
    socket.getaddrinfo = _getaddrinfo

if __name__ == '__main__':
    import sys
    for h in sys.argv[1:]: print(h, resolve(h))
