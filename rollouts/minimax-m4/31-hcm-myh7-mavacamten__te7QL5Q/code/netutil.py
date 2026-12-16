"""Small DNS helper for this container.

The container's default resolver is unreachable, while the host DNS service at
192.168.64.1:53 answers.  This module patches socket.getaddrinfo at import time
so requests/urllib can use normal hostnames without changing system files.
"""
import socket, struct, random, functools

DNS_SERVER = "192.168.64.1"
_cache = {}

def _query(name, qtype=1):
    ident = random.randint(0, 65535)
    q = struct.pack(">HHHHHH", ident, 0x0100, 1, 0, 0, 0)
    for part in name.rstrip('.').split('.'):
        q += bytes([len(part)]) + part.encode()
    q += b"\x00" + struct.pack(">HH", qtype, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(8)
    s.sendto(q, (DNS_SERVER, 53))
    data, _ = s.recvfrom(65535)
    s.close()
    if struct.unpack(">H", data[:2])[0] != ident:
        raise RuntimeError("DNS transaction id mismatch")
    # skip header and question
    off = 12
    while data[off] != 0:
        off += 1 + data[off]
    off += 5
    answers = []
    qd, an, ns, ar = struct.unpack(">HHHH", data[4:12])
    for _ in range(an):
        # compressed name
        if data[off] & 0xC0 == 0xC0:
            off += 2
        else:
            while data[off] != 0:
                off += 1 + data[off]
            off += 1
        typ, cls, ttl, rdlen = struct.unpack(">HHIH", data[off:off+10])
        off += 10
        rdata = data[off:off+rdlen]
        off += rdlen
        if typ == 1 and rdlen == 4:
            answers.append(socket.inet_ntoa(rdata))
        elif typ == 28 and rdlen == 16:
            answers.append(socket.inet_ntop(socket.AF_INET6, rdata))
    return answers

def resolve(name):
    if name in _cache:
        return _cache[name]
    try:
        ans = _query(name)
    except Exception:
        ans = []
    if not ans:
        raise socket.gaierror(socket.EAI_NONAME, "DNS lookup failed for " + name)
    _cache[name] = ans
    return ans

_orig_getaddrinfo = socket.getaddrinfo
def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if host in (None, "localhost", "127.0.0.1", "::1"):
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    try:
        addrs = resolve(host)
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    out = []
    for a in addrs:
        af = socket.AF_INET6 if ":" in a else socket.AF_INET
        if family not in (0, af):
            continue
        sockaddr = (a, port, 0, 0) if af == socket.AF_INET6 else (a, port)
        out.append((af, type, proto, "", sockaddr))
    return out or _orig_getaddrinfo(host, port, family, type, proto, flags)

socket.getaddrinfo = _getaddrinfo

if __name__ == "__main__":
    import sys
    for h in sys.argv[1:]:
        print(h, resolve(h))
