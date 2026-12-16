"""Minimal network helper: this container has no working system DNS, but UDP/53 to
8.8.8.8 and outbound TCP/443 work.  We resolve names ourselves and patch
socket.getaddrinfo so that requests/urllib work transparently."""
import socket, struct, random, functools, time

_CACHE = {}
_SERVERS = ["8.8.8.8", "1.1.1.1", "8.8.4.4"]
import json as _json, os as _os
_CACHE_FILE = "/tmp/dns_cache.json"
if _os.path.exists(_CACHE_FILE):
    try:
        _CACHE = _json.load(open(_CACHE_FILE))
    except Exception:
        _CACHE = {}

def _decode_name(data, off):
    labels = []
    jumped = False
    end = off
    while True:
        l = data[off]
        if (l & 0xC0) == 0xC0:
            ptr = ((l & 0x3F) << 8) | data[off + 1]
            if not jumped:
                end = off + 2
            off = ptr
            jumped = True
            continue
        if l == 0:
            off += 1
            break
        labels.append(data[off + 1:off + 1 + l].decode(errors="ignore"))
        off += 1 + l
    return ".".join(labels), (end if jumped else off)

def _dns_query(name, server, qtype=1, timeout=6.0):
    tid = random.randint(0, 65535)
    hdr = struct.pack(">HHHHHH", tid, 0x0100, 1, 0, 0, 0)
    qn = b"".join(bytes([len(p)]) + p.encode() for p in name.split(".")) + b"\x00"
    pkt = hdr + qn + struct.pack(">HH", qtype, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(timeout)
    try:
        s.sendto(pkt, (server, 53))
        data, _ = s.recvfrom(4096)
    finally:
        s.close()
    ancount = struct.unpack(">H", data[6:8])[0]
    off = 12
    while data[off] != 0:
        off += 1 + data[off]
    off += 5
    a, cname = [], None
    for _ in range(ancount):
        _, off = _decode_name(data, off)
        typ, cls, ttl, rdl = struct.unpack(">HHIH", data[off:off + 10])
        off += 10
        rdata = data[off:off + rdl]
        if typ == 1 and rdl == 4:
            a.append(socket.inet_ntoa(rdata))
        elif typ == 5:
            cname, _ = _decode_name(data, off)
        off += rdl
    return a, cname

def resolve(name):
    if name in _CACHE:
        return _CACHE[name]
    if all(c.isdigit() or c == "." for c in name):
        return [name]
    ips = []
    for srv in _SERVERS:
        try:
            a, _ = _dns_query(name, srv)
            if a:
                ips = a
                break
        except Exception:
            time.sleep(0.2)
    _CACHE[name] = ips
    try:
        _json.dump(_CACHE, open(_CACHE_FILE, "w"))
    except Exception:
        pass
    return ips

_orig_getaddrinfo = socket.getaddrinfo

@functools.lru_cache(maxsize=4096)
def _patched(host, port, family=0, type=0, proto=0, flags=0):
    ips = resolve(host)
    if not ips:
        raise socket.gaierror(f"no DNS answer for {host}")
    res = []
    for ip in ips:
        res.append(_orig_getaddrinfo(ip, port, family, type, proto, flags)[0])
    return res

def install():
    socket.getaddrinfo = lambda host, port, family=0, type=0, proto=0, flags=0: _patched(
        host, port, family, type, proto, flags)

install()

if __name__ == "__main__":
    import sys
    for h in sys.argv[1:]:
        print(h, resolve(h))
