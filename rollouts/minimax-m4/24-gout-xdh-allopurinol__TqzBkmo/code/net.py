"""DNS shim: the container's default resolver (127.0.0.11) returns SERVFAIL,
but UDP/53 to public resolvers works. Patch socket.getaddrinfo to use them."""
import socket, struct, random, functools

SERVERS = ["8.8.8.8", "1.1.1.1", "192.168.64.1"]
_cache = {}

def _query(name, qtype, server, timeout=4.0):
    tid = random.randint(0, 65535)
    hdr = struct.pack(">HHHHHH", tid, 0x0100, 1, 0, 0, 0)
    qn = b"".join(bytes([len(p)]) + p.encode() for p in name.split(".")) + b"\x00"
    pkt = hdr + qn + struct.pack(">HH", qtype, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(timeout)
    try:
        s.sendto(pkt, (server, 53))
        d, _ = s.recvfrom(4096)
    finally:
        s.close()
    flags = struct.unpack(">H", d[2:4])[0]
    if flags & 0x000F != 0:
        raise RuntimeError("rcode %d" % (flags & 0xF))
    qd, an = struct.unpack(">HH", d[4:8])
    off = 12
    for _ in range(qd):
        while d[off] != 0:
            off += 1 + d[off]
        off += 5
    out = []
    for _ in range(an):
        if d[off] & 0xC0 == 0xC0:
            off += 2
        else:
            while d[off] != 0:
                off += 1 + d[off]
            off += 1
        rtype, rclass, ttl, rdlen = struct.unpack(">HHIH", d[off:off + 10])
        off += 10
        if rtype == 1 and rdlen == 4:
            out.append(socket.inet_ntop(socket.AF_INET, d[off:off + 4]))
        elif rtype == 28 and rdlen == 16:
            out.append(socket.inet_ntop(socket.AF_INET6, d[off:off + 16]))
        off += rdlen
    return out

def resolve(host, refresh=False):
    if host in _cache and not refresh:
        return _cache[host]
    try:
        socket.inet_aton(host)
        return [host]
    except OSError:
        pass
    ips = []
    err = None
    for srv in SERVERS:
        try:
            for ip in _query(host, 1, srv):
                if ip not in ips:
                    ips.append(ip)
        except Exception as e:
            err = e
    if not ips:
        raise socket.gaierror("DNS failed for %s (%s)" % (host, err))
    _cache[host] = ips
    return ips


def _gai(host, port, family=0, type=0, proto=0, flags=0):
    ips = resolve(host)
    port = int(port) if port else 0
    res = []
    for ip in ips:
        fam = socket.AF_INET6 if ":" in ip else socket.AF_INET
        if family not in (0, socket.AF_UNSPEC, fam):
            continue
        st = socket.SOCK_STREAM if type in (0, socket.SOCK_STREAM) else type
        res.append((fam, st, proto, "", (ip, port)))
    return res

def install():
    socket.getaddrinfo = _gai
    socket.gethostbyname = lambda h: resolve(h)[0]

install()
