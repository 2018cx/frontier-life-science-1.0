"""Minimal DNS + HTTP helpers.

The container's system resolver (127.0.0.11) has no upstream nameserver, so
name resolution fails.  Outbound UDP/53 to public resolvers works, so this
module performs its own A-record lookups and patches socket.getaddrinfo so
that requests/urllib can be used normally.
"""
import socket
import struct
import random
import time
import functools

RESOLVERS = [("8.8.8.8", 53), ("1.1.1.1", 53)]
_cache = {}
_pinned = {}


def _build_query(name, qtype=1):
    q = b""
    for part in name.rstrip(".").split("."):
        q += bytes([len(part)]) + part.encode()
    q += b"\x00"
    header = struct.pack(">HHHHHH", random.randint(0, 65535), 0x0100, 1, 0, 0, 0)
    return header + q + struct.pack(">HH", qtype, 1)


def _parse_answer(data):
    # very small parser: skip header + question, walk answers for A records
    if len(data) < 12:
        return []
    qd, an = struct.unpack(">HH", data[4:8])
    off = 12
    for _ in range(qd):
        while data[off] != 0:
            off += 1 + data[off]
        off += 1 + 4
    out = []
    for _ in range(an):
        # name (may be compressed)
        if data[off] & 0xC0 == 0xC0:
            off += 2
        else:
            while data[off] != 0:
                off += 1 + data[off]
            off += 1
        rtype, rclass, ttl, rdlen = struct.unpack(">HHIH", data[off:off + 10])
        off += 10
        if rtype == 1 and rdlen == 4:
            out.append(socket.inet_ntoa(data[off:off + 4]))
        off += rdlen
    return out


def resolve(name, timeout=6.0):
    if name in _cache:
        return _cache[name]
    try:
        socket.inet_aton(name)
        _cache[name] = [name]
        return [name]
    except OSError:
        pass
    for server, port in RESOLVERS:
        for attempt in range(2):
            s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
            s.settimeout(timeout)
            try:
                s.sendto(_build_query(name), (server, port))
                data, _ = s.recvfrom(4096)
                ips = _parse_answer(data)
                if ips:
                    _cache[name] = ips
                    return ips
            except Exception:
                time.sleep(0.3)
            finally:
                s.close()
    raise OSError("DNS resolution failed for %s" % name)


def install():
    """Patch socket.getaddrinfo to use our resolver."""
    orig = socket.getaddrinfo

    @functools.wraps(orig)
    def patched(host, port, family=0, type=0, proto=0, flags=0):
        try:
            ips = resolve(host)
        except OSError:
            return orig(host, port, family, type, proto, flags)
        if host in _pinned:
            ips = [ips[_pinned[host] % len(ips)]]
        res = []
        for ip in ips:
            res.append((socket.AF_INET, socket.SOCK_STREAM, 6, "", (ip, port)))
        return res

    socket.getaddrinfo = patched


def rotate(host):
    """Move to the next resolved IP for a host (after a connection failure)."""
    try:
        n = len(resolve(host))
    except OSError:
        return
    _pinned[host] = _pinned.get(host, 0) + 1


def urlparse_host(url):
    from urllib.parse import urlparse
    return urlparse(url).hostname


def robust_get(url, tries=6, timeout=60, **kw):
    """GET with IP rotation + retry."""
    import requests
    from urllib.parse import urlparse
    host = urlparse(url).hostname
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, timeout=timeout, headers={"User-Agent": "research-analysis/1.0"},
                             **kw)
            if r.status_code in (200, 206, 304):
                return r
            last = r
        except Exception as e:  # noqa
            last = e
        rotate(host)
        time.sleep(1.5 + i)
    raise RuntimeError("failed %s: %s" % (url, str(last)[:200]))


def robust_stream(url, tries=6, timeout=90):
    """Open a streaming GET (for large files) with retries."""
    import requests
    from urllib.parse import urlparse
    host = urlparse(url).hostname
    last = None
    for i in range(tries):
        try:
            r = requests.get(url, timeout=timeout, stream=True,
                             headers={"User-Agent": "research-analysis/1.0"})
            if r.status_code in (200, 206):
                return r
            last = r
        except Exception as e:  # noqa
            last = e
        rotate(host)
        time.sleep(1.5 + i)
    raise RuntimeError("failed stream %s: %s" % (url, str(last)[:200]))


def fetch(url, dest=None, timeout=120, headers=None, method="GET"):
    import requests
    h = {"User-Agent": "research-analysis/1.0 (python-requests)"}
    if headers:
        h.update(headers)
    r = requests.request(method, url, timeout=timeout, headers=h, stream=True)
    if dest:
        n = 0
        with open(dest, "wb") as fh:
            for chunk in r.iter_content(chunk_size=1 << 20):
                if chunk:
                    fh.write(chunk)
                    n += len(chunk)
        return r.status_code, n, r.headers
    return r
