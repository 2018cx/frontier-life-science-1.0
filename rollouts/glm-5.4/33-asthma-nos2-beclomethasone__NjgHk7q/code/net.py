"""Network helper: the container resolver (127.0.0.11) is broken, so resolve names
with a public recursive resolver over UDP (8.8.8.8 / 1.1.1.1) and patch getaddrinfo."""
import socket, struct, random, os, time, hashlib, sys, json, urllib.request, urllib.parse, ssl
_real = socket.getaddrinfo
def _dns_query(name, server):
    tid = random.randrange(65536)
    pkt = struct.pack('>HHHHHH', tid, 0x0100, 1, 0, 0, 0)
    for p in name.split('.'):
        pkt += bytes([len(p)]) + p.encode()
    pkt += b'\x00' + struct.pack('>HH', 1, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.settimeout(6)
    try:
        s.sendto(pkt, (server, 53)); d, _ = s.recvfrom(2048)
    finally:
        s.close()
    rcode = d[3] & 15; qd, an = struct.unpack('>HH', d[4:8])
    if rcode != 0 or an == 0: return []
    i = 12
    while d[i] != 0:
        if d[i] & 0xC0: i += 1; break
        i += d[i] + 1
    i += 5
    out = []
    for _ in range(an):
        if d[i] & 0xC0: i += 2
        else:
            while d[i] != 0: i += d[i] + 1
            i += 1
        typ, cls, ttl, rdl = struct.unpack('>HHIH', d[i:i+10]); i += 10
        if typ == 1: out.append(socket.inet_ntoa(d[i:i+4]))
        i += rdl
    return out
_cache = {}
_CACHE_FILE = '/app/data/raw/dns_cache.json'
def _load():
    try:
        _cache.update(json.load(open(_CACHE_FILE)))
    except Exception:
        pass
def resolve(name):
    if name in _cache and _cache[name]: return _cache[name]
    import json as _j
    ips = []
    for attempt in range(6):
        for srv in ('8.8.8.8', '1.1.1.1'):
            try:
                ips = _dns_query(name, srv)
                if ips: break
            except Exception:
                pass
        if ips: break
        time.sleep(1 + attempt)
    if ips:
        _cache[name] = ips
        try:
            d = {}
            try: d = _j.load(open(_CACHE_FILE))
            except Exception: pass
            d[name] = ips; json.dump(d, open(_CACHE_FILE, 'w'))
        except Exception:
            pass
    return ips
def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if family == socket.AF_INET6: return []
    try: ips = resolve(host)
    except Exception: ips = []
    if not ips:
        return _real(host, port, family, type, proto, flags)
    return [(socket.AF_INET, type, proto, '', (ip, port)) for ip in ips]
socket.getaddrinfo = getaddrinfo
_load()
RAW = '/app/data/raw'
def fetch(url, dest=None, timeout=120, retries=4, headers=None, quiet=False):
    """Download url (to dest file or memory). Returns bytes or dest path."""
    os.makedirs(RAW, exist_ok=True)
    if dest:
        dest = dest if dest.startswith('/') else os.path.join(RAW, dest)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            if not quiet: print('cached', dest, os.path.getsize(dest), flush=True)
            return dest
    last = None
    for k in range(retries):
        try:
            req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (research script)', **(headers or {})})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                data = r.read()
            if dest:
                tmp = dest + '.part'
                open(tmp, 'wb').write(data); os.replace(tmp, dest)
                if not quiet: print('saved', dest, len(data), url, flush=True)
                return dest
            return data
        except Exception as e:
            last = e
            if not quiet: print('retry', k, url, repr(e)[:200], flush=True)
            time.sleep(2 * (k + 1))
    raise last

class _Conn:
    """HTTPS GET through an explicitly resolved IP with correct SNI (container DNS is broken)."""
    def __init__(self, host, ip_index=0):
        import http.client
        self.host = host; self.ip_index = ip_index
        self.c = http.client.HTTPSConnection(host, timeout=60, context=ssl.create_default_context())
        self.c._create_connection = self._conn
    def _conn(self, address, timeout, source_address=None):
        ips = resolve(address[0])
        return socket.create_connection((ips[self.ip_index % len(ips)], address[1]), timeout, source_address)
    def get(self, path, headers=None):
        import http.client
        self.c.request('GET', path, headers={'User-Agent': 'Mozilla/5.0 (research script)', 'Connection': 'keep-alive', **(headers or {})})
        r = self.c.getresponse(); data = r.read()
        return r.status, dict(r.getheaders()), data
def fetch(url, dest=None, timeout=120, retries=4, headers=None, quiet=False):
    """Download url (to dest file or memory). Returns dest path or bytes."""
    import ssl
    os.makedirs(RAW, exist_ok=True)
    if dest:
        dest = dest if dest.startswith('/') else os.path.join(RAW, dest)
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        if os.path.exists(dest) and os.path.getsize(dest) > 0:
            if not quiet: print('cached', dest, os.path.getsize(dest), flush=True)
            return dest
    u = urllib.parse.urlsplit(url)
    last = None
    for k in range(retries):
        try:
            hops = 0
            while True:
                st, hd, data = _Conn(u.netloc, k).get(u.path + ('?' + u.query if u.query else ''), headers)
                if st in (301, 302, 303, 307, 308) and hops < 6:
                    loc = hd.get('location') or hd.get('Location'); hops += 1
                    u2 = urllib.parse.urlsplit(loc)
                    u = urllib.parse.urlsplit(urllib.parse.urljoin(u.geturl(), loc)) if not u2.netloc else u2
                    if not quiet: print('redirect ->', u.geturl(), flush=True)
                    continue
                break
            if st != 200:
                e = RuntimeError(f'HTTP {st} {url}')
                # the container's egress path intermittently answers 404 for valid URLs, so 4xx is retried too
                raise e
            if dest:
                tmp = dest + '.part'
                open(tmp, 'wb').write(data); os.replace(tmp, dest)
                if not quiet: print('saved', dest, len(data), url, flush=True)
                return dest
            return data
        except Exception as e:
            last = e
            if not quiet: print('retry', k, url, repr(e)[:160], flush=True)
            time.sleep(2 * (k + 1))
    raise last
if __name__ == '__main__':
    sys.stdout.write(fetch(sys.argv[1]).decode()[:2000])
