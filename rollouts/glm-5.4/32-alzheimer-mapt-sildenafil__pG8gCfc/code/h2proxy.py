"""Minimal HTTP/2 (h2c) client for the egress proxy at 192.168.64.1:17897.
The proxy rejects HTTP/1.1 ('invalid header'); it accepts cleartext HTTP/2.
Supports: plain http absolute requests, and CONNECT tunnels carrying TLS via ssl.MemoryBIO.
"""
import socket, ssl, sys, time

PREFACE = b"PRI * HTTP/2.0\r\n\r\nSM\r\n\r\n"

def frame(ftype, flags, sid, payload):
    return len(payload).to_bytes(3, "big") + bytes([ftype, flags]) + sid.to_bytes(4, "big") + payload

def hpack_literal(name, value):
    # literal header field never indexed, new name (0x10), no huffman
    out = b"\x10"
    for s in (name, value):
        b = s.encode()
        assert len(b) < 127
        out += bytes([len(b)]) + b
    return out

class H2Conn:
    def __init__(self, host="192.168.64.1", port=17897, timeout=60):
        self.sock = socket.create_connection((host, port), timeout=timeout)
        self.sock.settimeout(timeout)
        self.buf = b""
        self.streams = {}  # sid -> dict(headers, data, ended)
        self.next_sid = 1
        self.sock.sendall(PREFACE + frame(0x4, 0, 0, b""))
        self.window = 65535
        self._handshake()

    def _read_frame(self):
        while len(self.buf) < 9:
            chunk = self.sock.recv(65536)
            if not chunk:
                raise EOFError("proxy closed")
            self.buf += chunk
        ln = int.from_bytes(self.buf[:3], "big")
        ftype, flags = self.buf[3], self.buf[4]
        sid = int.from_bytes(self.buf[5:9], "big") & 0x7fffffff
        while len(self.buf) < 9 + ln:
            chunk = self.sock.recv(65536)
            if not chunk:
                raise EOFError("proxy closed mid-frame")
            self.buf += chunk
        payload = self.buf[9:9 + ln]
        self.buf = self.buf[9 + ln:]
        return ftype, flags, sid, payload

    def _handshake(self):
        # read server SETTINGS, ack it
        ftype, flags, sid, payload = self._read_frame()
        assert ftype == 4, ftype
        self.sock.sendall(frame(0x4, 1, 0, b""))

    def request(self, method, authority, path, scheme="http", extra=None, timeout=60):
        sid = self.next_sid
        self.next_sid += 2
        hdrs = [(":method", method)]
        if method != "CONNECT":
            hdrs += [(":scheme", scheme), (":path", path)]
        hdrs += [(":authority", authority)]
        hdrs += [("user-agent", "python-h2/0.1"), ("accept", "*/*")]
        for k, v in (extra or []):
            hdrs.append((k, v))
        block = b"".join(hpack_literal(k, v) for k, v in hdrs)
        self.streams[sid] = {"headers": None, "data": b"", "ended": False, "trailers": None}
        self.sock.sendall(frame(0x1, 0x4, sid, block))
        # pump frames until this stream ends
        deadline = time.time() + timeout
        while not self.streams[sid]["ended"]:
            if time.time() > deadline:
                raise TimeoutError("stream %d" % sid)
            self._pump()
        return self.streams[sid]

    def _pump(self):
        ftype, flags, sid, payload = self._read_frame()
        st = self.streams.get(sid)
        if ftype == 0x4:  # SETTINGS
            self.sock.sendall(frame(0x4, 1, 0, b""))
        elif ftype == 0x6:  # PING
            self.sock.sendall(frame(0x6, 1, 0, payload))
        elif ftype == 0x8:  # WINDOW_UPDATE
            pass
        elif ftype == 0x7:  # GOAWAY
            raise RuntimeError("GOAWAY: %r" % payload[:64])
        elif ftype == 0x1 and st is not None:  # HEADERS
            if st["headers"] is None:
                st["headers"] = payload  # raw HPACK (not decoded)
                if flags & 0x1:
                    st["ended"] = True
            if flags & 0x1 and st["headers"] is not None and st["data"]:
                st["ended"] = True
        elif ftype == 0x0 and st is not None:  # DATA
            st["data"] += payload
            if flags & 0x1:
                st["ended"] = True
        elif ftype == 0x3:  # RST_STREAM
            if st is not None:
                st["ended"] = True
                st["rst"] = payload

class Tunnel:
    """TLS-over-CONNECT tunnel using ssl.MemoryBIO over an H2 stream."""
    def __init__(self, conn, host, port=443, timeout=60):
        self.conn = conn
        self.host = host
        self.port = port
        self.sid = conn.next_sid
        conn.next_sid += 2
        hdrs = [(":method", "CONNECT"), (":authority", "%s:%d" % (host, port)),
                ("user-agent", "python-h2/0.1")]
        block = b"".join(hpack_literal(k, v) for k, v in hdrs)
        conn.streams[self.sid] = {"headers": None, "data": b"", "ended": False, "tunnel": self}
        conn.sock.sendall(frame(0x1, 0x4, self.sid, block))
        self.tls_in = ssl.MemoryBIO()
        self.tls_out = ssl.MemoryBIO()
        ctx = ssl.create_default_context()
        self.tls = ctx.wrap_bio(self.tls_in, self.tls_out, server_hostname=host)
        self.pending = b""
        self.connected = False
        self.timeout = timeout

    def _send_data(self, data):
        # split into <=16KB frames; respect simple flow control (assume large window)
        while data:
            chunk, data = data[:16384], data[16384:]
            self.conn.sock.sendall(frame(0x0, 0, self.sid, chunk))

    def _pump_once(self):
        ftype, flags, sid, payload = self.conn._read_frame()
        st = self.conn.streams.get(sid)
        if ftype == 0x4:
            self.conn.sock.sendall(frame(0x4, 1, 0, b""))
        elif ftype == 0x6:
            self.conn.sock.sendall(frame(0x6, 1, 0, payload))
        elif ftype == 0x7:
            raise RuntimeError("GOAWAY")
        elif ftype == 0x3:
            raise RuntimeError("RST_STREAM on tunnel")
        elif sid == self.sid and ftype == 0x1:
            if not self.connected:
                self.connected = True
                self.connect_headers = payload
                # enqueue end of CONNECT response stream? DATA follows
        elif sid == self.sid and ftype == 0x0:
            self.tls_in.write(payload)
        elif ftype == 0x8:
            pass

    def handshake(self):
        while True:
            try:
                self.tls.do_handshake()
                break
            except ssl.SSLWantReadError:
                self._flush_out()
                self._pump_once()
        self._flush_out()

    def _flush_out(self):
        out = self.tls_out.read()
        if out:
            self._send_data(out)

    def send(self, data):
        self.tls.write(data)
        self._flush_out()

    def recv(self):
        while True:
            try:
                d = self.tls.read(65536)
                return d
            except ssl.SSLWantReadError:
                self._flush_out()
                self._pump_once()

def http_get(url, timeout=120, headers=None):
    """Very small GET over the proxy tunnel. Returns (status, headers_dict, body)."""
    from urllib.parse import urlsplit
    u = urlsplit(url)
    conn = H2Conn(timeout=timeout)
    if u.scheme == "https":
        t = Tunnel(conn, u.hostname, u.port or 443, timeout=timeout)
        t.handshake()
        path = u.path or "/"
        if u.query:
            path += "?" + u.query
        req = "GET %s HTTP/1.1\r\nHost: %s\r\nUser-Agent: python-h2/0.1\r\nAccept: *//\r\nConnection: close\r\n" % (path, u.hostname)
        for k, v in (headers or {}).items():
            req += "%s: %s\r\n" % (k, v)
        req += "\r\n"
        t.send(req.encode())
        raw = b""
        while True:
            try:
                d = t.recv()
            except (ssl.SSLEOFError, EOFError):
                break
            if not d:
                break
            raw += d
        head, _, body = raw.partition(b"\r\n\r\n")
        lines = head.decode("latin1").split("\r\n")
        status = int(lines[0].split()[1]) if len(lines[0].split()) > 1 else 0
        hdrs = {}
        for ln in lines[1:]:
            if ":" in ln:
                k, v = ln.split(":", 1)
                hdrs[k.strip().lower()] = v.strip()
        return status, hdrs, body
    else:
        r = conn.request("GET", u.hostname, u.path or "/", scheme="http", timeout=timeout)
        return r

if __name__ == "__main__":
    url = sys.argv[1]
    t0 = time.time()
    status, hdrs, body = http_get(url)
    print(status, hdrs, len(body), "%.1fs" % (time.time() - t0))
    sys.stdout.write(body[:2000].decode("utf-8", "replace"))
