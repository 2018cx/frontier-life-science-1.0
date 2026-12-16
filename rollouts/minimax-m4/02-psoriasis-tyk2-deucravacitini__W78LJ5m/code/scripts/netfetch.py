#!/usr/bin/env python3
"""DNS-resolving HTTP fetch wrapper for this container's empty Docker resolver.

Only used because socket.getaddrinfo fails for public hosts. DNS responses are
queried directly from 8.8.8.8 and the resolved IPv4 address is cached locally.
"""
import argparse, hashlib, json, os, socket, struct, sys, time
from pathlib import Path
import requests

DNS_SERVER = "8.8.8.8"
CACHE = Path("/app/analysis/logs/dns_cache.json")
_cache = json.loads(CACHE.read_text()) if CACHE.exists() else {}
_orig_getaddrinfo = socket.getaddrinfo


def _decode_name(data, off):
    labels = []
    jumped = False
    end = off
    while True:
        n = data[off]
        if n & 0xC0 == 0xC0:
            ptr = ((n & 0x3F) << 8) | data[off + 1]
            if not jumped:
                end = off + 2
            jumped = True
            off = ptr
            continue
        off += 1
        if n == 0:
            if not jumped:
                end = off
            return ".".join(labels), end
        labels.append(data[off:off+n].decode("ascii"))
        off += n


def resolve4(host):
    host = host.rstrip(".").lower()
    if host in _cache:
        return _cache[host]
    ident = int.from_bytes(os.urandom(2), "big")
    q = struct.pack(">HHHHHH", ident, 0x0100, 1, 0, 0, 0)
    for label in host.split("."):
        q += bytes([len(label)]) + label.encode()
    q += b"\0" + struct.pack(">HH", 1, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    s.settimeout(5)
    s.sendto(q, (DNS_SERVER, 53))
    data, _ = s.recvfrom(4096)
    rid, flags, qd, an, ns, ar = struct.unpack(">HHHHHH", data[:12])
    if rid != ident or not flags & 0x8000:
        raise RuntimeError("bad DNS response")
    off = 12
    for _ in range(qd):
        _, off = _decode_name(data, off)
        off += 4
    answers = []
    for _ in range(an):
        _, off = _decode_name(data, off)
        typ, cls, ttl, rdlen = struct.unpack(">HHIH", data[off:off+10])
        off += 10
        if typ == 1 and cls == 1 and rdlen == 4:
            answers.append(socket.inet_ntoa(data[off:off+4]))
        off += rdlen
    if not answers:
        raise RuntimeError(f"no A record for {host}")
    _cache[host] = answers[0]
    CACHE.parent.mkdir(parents=True, exist_ok=True)
    CACHE.write_text(json.dumps(_cache, indent=1, sort_keys=True))
    return answers[0]


def patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if isinstance(host, bytes):
        host = host.decode()
    try:
        ip = socket.inet_aton(host)
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    except OSError:
        pass
    try:
        ip = resolve4(host)
    except Exception:
        return _orig_getaddrinfo(host, port, family, type, proto, flags)
    return [(socket.AF_INET, socket.SOCK_STREAM, 6, "", (ip, int(port)))]


socket.getaddrinfo = patched_getaddrinfo


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("url")
    ap.add_argument("-o", "--output")
    ap.add_argument("--timeout", type=float, default=120)
    ap.add_argument("--header", action="append", default=[])
    a = ap.parse_args()
    headers = dict(h.split(":", 1) for h in a.header)
    headers = {k.strip(): v.strip() for k, v in headers.items()}
    last = None
    for attempt in range(8):
        try:
            r = requests.get(a.url, headers=headers, timeout=a.timeout, stream=True, allow_redirects=True)
            if r.status_code not in (429, 500, 502, 503, 504):
                break
            last = RuntimeError(f"HTTP {r.status_code}")
        except (requests.ConnectionError, requests.Timeout) as e:
            last = e
        time.sleep(min(2 ** attempt, 20))
    else:
        raise last
    print(f"GET {a.url}\nattempt={attempt + 1}\nstatus={r.status_code}\nfinal_url={r.url}\ncontent_type={r.headers.get('content-type')}\ncontent_length={r.headers.get('content-length')}", file=sys.stderr)
    r.raise_for_status()
    if a.output:
        p = Path(a.output); p.parent.mkdir(parents=True, exist_ok=True)
        h = hashlib.sha256()
        n = 0
        with p.open("wb") as f:
            for chunk in r.iter_content(1 << 20):
                if chunk:
                    f.write(chunk); h.update(chunk); n += len(chunk)
        print(f"output={p}\nbytes={n}\nsha256={h.hexdigest()}", file=sys.stderr)
    else:
        sys.stdout.buffer.write(r.content)
        print(f"bytes={len(r.content)}\nsha256={hashlib.sha256(r.content).hexdigest()}", file=sys.stderr)

if __name__ == "__main__":
    main()
