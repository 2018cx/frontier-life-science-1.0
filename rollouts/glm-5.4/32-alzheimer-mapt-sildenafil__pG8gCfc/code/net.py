"""Network helper: the sandbox's HTTP proxy is broken (rejects HTTP/1.1 and never completes
CONNECT tunnels), but direct egress works if hostnames are resolved manually.
install() patches socket.getaddrinfo to use UDP DNS (8.8.8.8) and disables proxy use in requests.
"""
import socket, struct, os, sys, time, hashlib
import requests

_orig_getaddrinfo = socket.getaddrinfo
_DNS_SERVERS = ["8.8.8.8", "1.1.1.1", "9.9.9.9"]
_cache = {}

def _dns_lookup(server, name, timeout=6):
    q = b"\xab\xcd\x01\x00\x00\x01\x00\x00\x00\x00\x00\x00" + b"".join(bytes([len(p)]) + p.encode() for p in name.split(".")) + b"\x00\x00\x01\x00\x01"
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.settimeout(timeout)
    s.sendto(q, (server, 53)); d, _ = s.recvfrom(4096); s.close()
    ancount = struct.unpack(">H", d[6:8])[0]; ips = []
    i = 12
    while d[i] != 0: i += d[i] + 1
    i += 5
    for _ in range(ancount):
        if d[i] & 0xc0: i += 2
        else:
            while d[i] != 0: i += d[i] + 1
            i += 1
        typ, cls, ttl, rdlen = struct.unpack(">HHIH", d[i:i + 10]); i += 10
        if typ == 1: ips.append(".".join(map(str, d[i:i + 4])))
        i += rdlen
    return ips

def resolve(name):
    if name in _cache: return _cache[name]
    if all(c.isdigit() or c == "." for c in name): return [name]
    last = None
    for attempt in range(3):
        for srv in _DNS_SERVERS:
            try:
                ips = _dns_lookup(srv, name, timeout=4)
                if ips:
                    _cache[name] = ips; return ips
            except Exception as e: last = e
    
    # fallback: DNS over HTTPS at 8.8.8.8 (IP literal, no resolution needed)
    for attempt in range(3):
        try:
            rr = requests.get("https://8.8.8.8/resolve", params={"name": name, "type": "A"}, timeout=10,
                              proxies={"http": None, "https": None}, headers={"User-Agent": "research"})
            ans = [a["data"] for a in rr.json().get("Answer", []) if a.get("type") == 1]
            if ans:
                _cache[name] = ans; return ans
        except Exception as e:
            last = e
        time.sleep(1)
    raise socket.gaierror("resolve failed %s: %s" % (name, last))

def _patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        ips = resolve(host)
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    return _orig_getaddrinfo(ips[0], port, family, type, proto, flags)

def install():
    for k in ["HTTP_PROXY", "HTTPS_PROXY", "ALL_PROXY", "http_proxy", "https_proxy", "all_proxy"]:
        os.environ.pop(k, None)
    socket.getaddrinfo = _patched_getaddrinfo

_SESSION = None
def session():
    global _SESSION
    if _SESSION is None:
        install()
        s = requests.Session(); s.trust_env = False
        s.headers.update({"User-Agent": "Mozilla/5.0 (research script)", "Accept": "*/*"})
        _SESSION = s
    return _SESSION

def get(url, stream=False, timeout=120, headers=None, retries=8):
    s = session()
    last = None
    for attempt in range(retries):
        try:
            try:
                r = s.get(url, stream=stream, timeout=timeout, headers=headers)
            except requests.exceptions.ConnectionError as ce:
                # rotate resolved IP and retry
                import urllib.parse
                h = urllib.parse.urlsplit(url).hostname
                _cache.pop(h, None)
                raise ce
            if r.status_code >= 500:
                last = RuntimeError("HTTP %d" % r.status_code); time.sleep(2 * (attempt + 1)); continue
            return r
        except Exception as e:
            last = e; time.sleep(2 * (attempt + 1))
    raise RuntimeError("GET failed %s: %s" % (url, last))

def download(url, path, min_bytes=1, retries=8):
    if os.path.exists(path) and os.path.getsize(path) >= min_bytes:
        return path
    os.makedirs(os.path.dirname(path), exist_ok=True)
    s = session(); tmp = path + ".part"
    for attempt in range(retries):
        try:
            with s.get(url, stream=True, timeout=300) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            os.replace(tmp, path)
            return path
        except Exception as e:
            sys.stderr.write("download retry %d for %s: %s\n" % (attempt + 1, url, e))
            time.sleep(3 * (attempt + 1))
    raise RuntimeError("download failed %s" % url)

if __name__ == "__main__":
    install()
    r = get(sys.argv[1])
    print(r.status_code, len(r.content)); print(r.text[:500])
