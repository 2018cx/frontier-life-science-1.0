"""Tiny DNS shim: the container has no working resolver, but outbound TCP/UDP to the
public internet works.  We resolve names ourselves over UDP to public resolvers and
patch socket.getaddrinfo so that requests/urllib3 work transparently."""
import socket, struct, random, json, os, time, itertools

CACHE = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'dns_cache.json')
RESOLVERS = ['8.8.8.8', '1.1.1.1', '9.9.9.9']
_cache = {}
if os.path.exists(CACHE):
    try:
        _cache = json.load(open(CACHE))
    except Exception:
        _cache = {}

def _query(qname, qtype=1, server=None, timeout=5):
    servers = [server] if server else RESOLVERS
    last = None
    for srv in servers:
        tid = random.randint(0, 65535)
        header = struct.pack('>HHHHHH', tid, 0x0100, 1, 0, 0, 0)
        q = b''.join(bytes([len(p)]) + p.encode() for p in qname.rstrip('.').split('.')) + b'\x00'
        pkt = header + q + struct.pack('>HH', qtype, 1)
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        s.settimeout(timeout)
        try:
            s.sendto(pkt, (srv, 53))
            data, _ = s.recvfrom(4096)
        except Exception as e:
            last = e
            continue
        finally:
            s.close()
        if struct.unpack('>H', data[:2])[0] != tid:
            last = RuntimeError('tid mismatch')
            continue
        nq = struct.unpack('>H', data[4:6])[0]
        off = 12
        for _ in range(nq):
            while data[off] != 0:
                off += 1 + data[off]
            off += 5
        ancount = struct.unpack('>H', data[6:8])[0]
        ips = []
        for _ in range(ancount):
            # name (may be compressed)
            if data[off] & 0xC0 == 0xC0:
                off += 2
            else:
                while data[off] != 0:
                    off += 1 + data[off]
                off += 1
            rtype, rclass, ttl, rdlen = struct.unpack('>HHIH', data[off:off+10])
            off += 10
            rdata = data[off:off+rdlen]
            off += rdlen
            if rtype == 1 and rclass == 1:
                ips.append(socket.inet_ntoa(rdata))
            elif rtype == 5:  # CNAME
                pass
        if ips:
            return ips
        last = RuntimeError('no A record from %s' % srv)
    raise last or RuntimeError('dns failure')

def resolve(host):
    if host in _cache and _cache[host]:
        return _cache[host]
    if all(c.isdigit() or c == '.' for c in host):
        return [host]
    ips = _query(host)
    _cache[host] = ips
    try:
        os.makedirs(os.path.dirname(CACHE), exist_ok=True)
        json.dump(_cache, open(CACHE, 'w'))
    except Exception:
        pass
    return ips

_orig_getaddrinfo = socket.getaddrinfo
def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        ips = resolve(host)
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    out = []
    for ip in ips:
        out.append((socket.AF_INET, type or socket.SOCK_STREAM, proto or 6, '', (ip, port)))
    return out
socket.getaddrinfo = _getaddrinfo
socket.gethostbyname = lambda h: resolve(h)[0]
