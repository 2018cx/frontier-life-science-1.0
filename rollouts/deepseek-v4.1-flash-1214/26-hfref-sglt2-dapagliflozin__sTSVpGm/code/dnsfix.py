"""Minimal DNS fallback: the container's embedded resolver drops public lookups.
Query 192.168.64.1 directly and cache A records for Python socket/requests."""
import socket, struct, random, threading
_orig_getaddrinfo = socket.getaddrinfo
_cache = {}
_lock = threading.Lock()

def _query(name, server='192.168.64.1', timeout=3.0):
    qid = random.randrange(65536)
    q = struct.pack('!HHHHHH', qid, 0x0100, 1, 0, 0, 0)
    q += b''.join(bytes([len(x)]) + x.encode('ascii') for x in name.rstrip('.').split('.'))
    q += b'\0' + struct.pack('!HH', 1, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(timeout)
    try:
        s.sendto(q, (server, 53))
        data, _ = s.recvfrom(4096)
    finally:
        s.close()
    if len(data) < 12 or data[:2] != q[:2]:
        raise socket.gaierror(socket.EAI_AGAIN, f'DNS response for {name}')
    ancount = struct.unpack('!H', data[6:8])[0]

    def skip_name(off):
        while True:
            n = data[off]
            if n == 0:
                return off + 1
            if n & 0xC0 == 0xC0:
                return off + 2
            off += 1 + n
    off = 12
    for _ in range(struct.unpack('!H', data[4:6])[0]):
        off = skip_name(off) + 4
    ips = []
    for _ in range(ancount):
        off = skip_name(off)
        typ, cls, ttl, rdlen = struct.unpack('!HHIH', data[off:off+10])
        off += 10
        rdata = data[off:off+rdlen]
        off += rdlen
        if typ == 1 and rdlen == 4:
            ips.append(socket.inet_ntop(socket.AF_INET, rdata))
    if not ips:
        raise socket.gaierror(socket.EAI_NONAME, f'No A record for {name}')
    return ips

def resolve(host):
    if host is None:
        return []
    try:
        socket.inet_aton(host)
        return [host]
    except OSError:
        pass
    with _lock:
        if host in _cache:
            return _cache[host]
    ips = _query(host)
    with _lock:
        _cache[host] = ips
    return ips

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if host is None or family == socket.AF_INET6:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    try:
        socket.inet_aton(host)
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    except OSError:
        pass
    ips = resolve(host)
    return [(socket.AF_INET, socket.SOCK_STREAM if type in (0, socket.SOCK_STREAM) else type, proto or 6, '', (ip, port or 0)) for ip in ips]

def install():
    socket.getaddrinfo = getaddrinfo
