"""Tiny HTTP CONNECT proxy so that tools that do not use our DNS patch (pip,
htslib/tabix over https, etc.) can reach the internet."""
import sys, os, socket, threading, select
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import net

def handle(conn):
    try:
        conn.settimeout(30)
        data = b""
        while b"\r\n\r\n" not in data:
            chunk = conn.recv(65536)
            if not chunk: return
            data += chunk
        head, rest = data.split(b"\r\n\r\n", 1)
        line = head.split(b"\r\n")[0].decode()
        method, target, _ = line.split(" ")
        if method == "CONNECT":
            host, port = target.rsplit(":", 1)
            print("CONNECT", host, port, flush=True)
            ips = net.resolve(host)
            if not ips:
                conn.sendall(b"HTTP/1.1 502 Bad Gateway\r\n\r\n"); return
            up = socket.create_connection((ips[0], int(port)), timeout=30)
            conn.sendall(b"HTTP/1.1 200 Connection established\r\n\r\n")
            socks = [conn, up]
            while True:
                r, _, e = select.select(socks, [], socks, 60)
                if e: break
                for s in r:
                    d = s.recv(65536)
                    if not d: return
                    (up if s is conn else conn).sendall(d)
        else:
            conn.sendall(b"HTTP/1.1 405 Method Not Allowed\r\n\r\n")
    except Exception as e:
        print("handle error:", type(e).__name__, str(e)[:200], flush=True)
    finally:
        try: conn.close()
        except Exception: pass

def main(port=8899):
    srv = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
    srv.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    srv.bind(("127.0.0.1", port)); srv.listen(64)
    print(f"proxy listening on 127.0.0.1:{port}", flush=True)
    while True:
        c, _ = srv.accept()
        threading.Thread(target=handle, args=(c,), daemon=True).start()

if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 8899)
