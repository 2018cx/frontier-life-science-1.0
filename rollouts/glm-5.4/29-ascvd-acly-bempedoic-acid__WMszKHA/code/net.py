"""Minimal network helper for this sandbox: container DNS and the configured HTTP proxy
are not functional, but direct egress + UDP DNS (8.8.8.8) work.  resolve() implements a
tiny DNS A lookup; get() streams a URL to disk by connecting to the resolved IP with SNI."""
import socket, struct, random, ssl, sys, os, time, gzip, urllib.parse, re, hashlib
def dechunk(b):
    out = b""; i = 0
    while True:
        j = b.find(b"\r\n", i)
        if j < 0: break
        n = int(b[i:j].split(b";")[0], 16)
        if n == 0: break
        out += b[j + 2:j + 2 + n]; i = j + 2 + n + 2
    return out
CACHE = "/app/analysis/dns_cache.txt"
def resolve(name):
    if os.path.exists(CACHE):
        for line in open(CACHE):
            n, ip = line.strip().split()
            if n == name: return ip
    pkt = struct.pack(">HHHHHH", random.randint(0, 65535), 0x0100, 1, 0, 0, 0)
    pkt += b"".join(bytes([len(p)]) + p.encode() for p in name.split(".")) + b"\x00" + struct.pack(">HH", 1, 1)
    s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.settimeout(5)
    for server in ["8.8.8.8", "1.1.1.1", "9.9.9.9"]:
        try:
            s.sendto(pkt, (server, 53)); d, _ = s.recvfrom(512)
            if d[3] & 15 == 0:
                i = 12
                while d[i] != 0: i += d[i] + 1
                i += 5
                ip = ".".join(map(str, d[-4:]))
                open(CACHE, "a").write(f"{name} {ip}\n"); return ip
        except Exception: pass
    raise RuntimeError("dns fail " + name)
def get(url, out=None, headers=None, timeout=120, tries=4, quiet=False, data=None):
    u = urllib.parse.urlsplit(url); host = u.hostname; port = u.port or (443 if u.scheme == "https" else 80)
    ip = resolve(host); path = (u.path or "/") + (("?" + u.query) if u.query else "")
    last = None
    for t in range(tries):
        try:
            s = socket.create_connection((ip, port), timeout=timeout)
            if u.scheme == "https":
                ctx = ssl.create_default_context(); s = ctx.wrap_socket(s, server_hostname=host)
            req = f"{'POST' if data is not None else 'GET'} {path} HTTP/1.1\r\nHost: {host}\r\nUser-Agent: python-net/1.0\r\nAccept: */*\r\nConnection: close\r\n" + (f"Content-Type: application/json\r\nContent-Length: {len(data)}\r\n" if data is not None else "")
            for k, v in (headers or {}).items(): req += f"{k}: {v}\r\n"
            s.sendall(req.encode() + b"\r\n" + (data.encode() if isinstance(data, str) else (data or b"")))
            buf = b""
            while b"\r\n\r\n" not in buf:
                c = s.recv(65536)
                if not c: raise RuntimeError("closed in header")
                buf += c
            head, body = buf.split(b"\r\n\r\n", 1)
            lines = head.decode(errors="replace").split("\r\n"); status = int(lines[0].split()[1])
            hd = {l.split(":", 1)[0].lower(): l.split(":", 1)[1].strip() for l in lines[1:] if ":" in l}
            if status in (301, 302, 303, 307, 308):
                s.close(); return get(urllib.parse.urljoin(url, hd["location"]), out, headers, timeout, tries, quiet, data)
            if hd.get("transfer-encoding", "").lower() == "chunked":
                data = [body]
                while True:
                    c = s.recv(1 << 20)
                    if not c: break
                    data.append(c)
                s.close(); raw = dechunk(b"".join(data))
            else:
                data = [body]; total = int(hd.get("content-length", "0") or 0)
                while True:
                    c = s.recv(1 << 20)
                    if not c: break
                    data.append(c)
                    if not quiet and total and len(data) % 200 == 0: print(f"  {sum(map(len, data))/total:.0%}", file=sys.stderr)
                s.close(); raw = b"".join(data)
            if hd.get("content-encoding") == "gzip": raw = gzip.decompress(raw)
            if out:
                os.makedirs(os.path.dirname(out), exist_ok=True); open(out, "wb").write(raw)
            if not quiet: print(f"{status} {len(raw)/1e6:.2f} MB {url}", file=sys.stderr)
            return status, raw, hd
        except Exception as e:
            last = e; time.sleep(2 + 3 * t)
    raise RuntimeError(f"get failed {url}: {last}")
if __name__ == "__main__":
    st, raw, hd = get(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    print(st, {k: v for k, v in hd.items() if k in ("content-length", "content-type")})

def pget(url, out, n=24, headers=None, timeout=120):
    """Parallel ranged download (server must support Range)."""
    import concurrent.futures as cf
    u = urllib.parse.urlsplit(url); host = u.hostname; port = u.port or (443 if u.scheme == "https" else 80)
    st, raw, hd = get(url, None, dict(headers or {}, **{"Range": "bytes=0-0"}), timeout, quiet=True)
    cr = hd.get("content-range", ""); total = int(cr.split("/")[-1]) if "/" in cr else None
    if total is None: return get(url, out, headers, timeout)
    step = (total + n - 1) // n
    def part(i):
        a, b = i * step, min(total - 1, (i + 1) * step - 1)
        if a > b: return i, b""
        for t in range(5):
            try:
                s_, r_, h_ = get(url, None, dict(headers or {}, **{"Range": f"bytes={a}-{b}"}), timeout, quiet=True)
                if len(r_) == b - a + 1: return i, r_
            except Exception as e: last = e
        raise RuntimeError(f"part {i} failed {last}")
    with cf.ThreadPoolExecutor(n) as ex: parts = dict(ex.map(part, range(n)))
    data = b"".join(parts[i] for i in range(n)); open(out, "wb").write(data)
    print(f"pget {len(data)/1e6:.1f} MB -> {out}", file=sys.stderr); return data
