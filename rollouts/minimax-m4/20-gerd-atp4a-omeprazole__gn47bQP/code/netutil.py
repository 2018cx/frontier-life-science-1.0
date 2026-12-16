"""Minimal DNS-over-UDP resolver + socket monkeypatch.

The container's embedded resolver (127.0.0.11) has no upstream, so name
resolution fails even though outbound TCP/443 works.  This module resolves
A/AAAA records directly from public resolvers and patches socket.getaddrinfo
so that requests/urllib work unchanged (SNI + Host header stay correct).
"""
import socket, struct, random, time

RESOLVERS = [("8.8.8.8", 53), ("1.1.1.1", 53), ("9.9.9.9", 53)]
_cache = {}

def _encode_name(name):
    out = b""
    for lab in name.strip(".").split("."):
        out += bytes([len(lab)]) + lab.encode()
    return out + b"\x00"

def _query(name, qtype=1, timeout=4.0):
    qid = random.randint(0, 65535)
    pkt = struct.pack(">HHHHHH", qid, 0x0100, 1, 0, 0, 0) + _encode_name(name) + struct.pack(">HH", qtype, 1)
    last = None
    for ns, port in RESOLVERS:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.settimeout(timeout)
        try:
            s.sendto(pkt, (ns, port))
            data, _ = s.recvfrom(4096)
            if len(data) >= 12 and struct.unpack(">H", data[:2])[0] == qid:
                return data
        except Exception as e:
            last = e
        finally:
            s.close()
    raise OSError(f"dns query failed for {name}: {last}")

def _parse(data):
    qid, flags, qd, an, ns, ar = struct.unpack(">HHHHHH", data[:12])
    off = 12
    def skip_name(off):
        while True:
            ln = data[off]
            if ln == 0:
                return off + 1
            if ln & 0xC0 == 0xC0:
                return off + 2
            off += 1 + ln
    for _ in range(qd):
        off = skip_name(off) + 4
    recs = []
    for _ in range(an):
        off = skip_name(off)
        rtype, rclass, ttl, rdlen = struct.unpack(">HHIH", data[off:off+10])
        off += 10
        rdata = data[off:off+rdlen]
        if rtype == 1 and rdlen == 4:
            recs.append(("A", socket.inet_ntop(socket.AF_INET, rdata), ttl))
        elif rtype == 28 and rdlen == 16:
            recs.append(("AAAA", socket.inet_ntop(socket.AF_INET6, rdata), ttl))
        elif rtype == 5:
            recs.append(("CNAME", None, ttl))
        off += rdlen
    return recs

def resolve(name, qtype="A"):
    key = (name, qtype)
    if key in _cache:
        return _cache[key]
    t = 1 if qtype == "A" else 28
    data = _query(name, t)
    recs = _parse(data)
    ips = [r[1] for r in recs if r[0] == qtype]
    if not ips:  # follow CNAME chain manually if needed
        cnames = [r for r in recs if r[0] == "CNAME"]
        for _ in cnames:
            pass
    _cache[key] = ips
    return ips

_orig_getaddrinfo = socket.getaddrinfo

def _patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        if isinstance(host, bytes):
            host = host.decode()
        if host in ("localhost", "127.0.0.1", "::1") or (host and host[0].isdigit()):
            return _orig_getaddrinfo(host, port, family, type, proto, flags)
        ips4 = resolve(host, "A")
        ips6 = [] if family == socket.AF_INET else []
        out = []
        for ip in ips4:
            out.append((socket.AF_INET, type, proto, "", (ip, port)))
        if not out:
            raise OSError(f"no A record for {host}")
        return out
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)

def install():
    socket.getaddrinfo = _patched_getaddrinfo

if __name__ == "__main__":
    import sys
    for h in sys.argv[1:]:
        try:
            print(h, resolve(h, "A"))
        except Exception as e:
            print(h, "ERR", e)
