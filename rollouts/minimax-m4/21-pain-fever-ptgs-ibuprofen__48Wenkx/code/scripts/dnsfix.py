"""Patch Python DNS resolution to use public UDP resolvers.

The container's embedded resolver returned NXDOMAIN-like failures for all
external hosts, although direct UDP DNS queries succeeded. This helper is
used only for downloading public raw data; it does not alter data values.
"""
import socket, struct, random, time

RESOLVERS = [("8.8.8.8", 53), ("1.1.1.1", 53)]
_cache = {}
_original_getaddrinfo = socket.getaddrinfo

def _query(name, qtype=1, timeout=4.0):
    ident = random.randrange(0, 65536)
    q = struct.pack("!HHHHHH", ident, 0x0100, 1, 0, 0, 0)
    q += b"".join(bytes([len(x)]) + x.encode() for x in name.rstrip(".").split(".")) + b"\0"
    q += struct.pack("!HH", qtype, 1)
    last = None
    for ns in RESOLVERS:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        s.settimeout(timeout)
        try:
            s.sendto(q, ns)
            data, _ = s.recvfrom(65535)
            if len(data) < 12:
                continue
            rid, flags, qd, an, ns_, ar = struct.unpack("!HHHHHH", data[:12])
            if rid != ident or not flags & 0x8000:
                continue
            off = 12
            for _ in range(qd):
                off = _skip_name(data, off)
                off += 4
            out = []
            for _ in range(an):
                off = _skip_name(data, off)
                typ, cls, ttl, rdlen = struct.unpack("!HHIH", data[off:off+10])
                off += 10
                rd = data[off:off+rdlen]
                if typ == 1 and rdlen == 4 and cls == 1:
                    out.append(socket.inet_ntop(socket.AF_INET, rd))
                off += rdlen
            if out:
                return out
        except Exception as e:
            last = e
        finally:
            s.close()
    if last:
        raise last
    return []

def _skip_name(data, off):
    while True:
        n = data[off]
        if n == 0:
            return off + 1
        if n & 0xC0 == 0xC0:
            return off + 2
        off += n + 1

def resolve(host):
    if host in _cache:
        return _cache[host]
    try:
        ip = socket.inet_aton(host)
        _cache[host] = [host]
        return [host]
    except OSError:
        pass
    ips = _query(host)
    if not ips:
        raise socket.gaierror(socket.EAI_NONAME, f"direct DNS found no A record for {host}")
    _cache[host] = ips
    return ips

def patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if not isinstance(host, str) or host in ("localhost", "127.0.0.1"):
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    infos = []
    for ip in resolve(host):
        infos.extend(_original_getaddrinfo(ip, port, socket.AF_INET, type, proto, flags))
    return infos

def install():
    socket.getaddrinfo = patched_getaddrinfo

install()
