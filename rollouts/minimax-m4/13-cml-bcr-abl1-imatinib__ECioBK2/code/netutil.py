"""Tiny network helper: the container's /etc/resolv.conf has no working
nameserver, but the host runs a resolver at 192.168.64.1:53.  We patch
socket.getaddrinfo to use it so that requests/urllib work normally."""
import socket, struct, functools, time

DNS_SERVERS = ["192.168.64.1", "127.0.0.11"]

def _dns_query(qname, qtype=1, server=None, timeout=4.0):
    servers = [server] if server else DNS_SERVERS
    last = None
    for srv in servers:
        try:
            tid = 0x1a2b
            header = struct.pack(">HHHHHH", tid, 0x0100, 1, 0, 0, 0)
            q = b"".join(bytes([len(p)]) + p.encode() for p in qname.rstrip('.').split('.')) + b"\x00"
            q += struct.pack(">HH", qtype, 1)
            s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM); s.settimeout(timeout)
            s.sendto(header + q, (srv, 53)); data, _ = s.recvfrom(4096); s.close()
            off = 12
            while data[off] != 0: off += data[off] + 1
            off += 5
            ips = []
            while off < len(data):
                while True:
                    l = data[off]
                    if l & 0xC0 == 0xC0: off += 2; break
                    off += l + 1
                    if l == 0: break
                rtype, rclass, ttl, rdlen = struct.unpack(">HHIH", data[off:off+10]); off += 10
                if rtype == 1 and rdlen == 4:
                    ips.append(socket.inet_ntoa(data[off:off+4]))
                off += rdlen
            if ips: return ips
        except Exception as e:
            last = e
    if last: raise last
    return []

_cache = {}
_orig_getaddrinfo = socket.getaddrinfo

def patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        infos = _orig_getaddrinfo(host, port, family, type, proto, flags)
        if infos: return infos
    except Exception:
        pass
    if host in _cache: ips = _cache[host]
    else:
        ips = _dns_query(host)
        _cache[host] = ips
    out = []
    for ip in ips:
        out.append((socket.AF_INET, socket.SOCK_STREAM, socket.IPPROTO_TCP, '', (ip, port)))
    if not out:
        raise socket.gaierror(f"cannot resolve {host}")
    return out

def install():
    socket.getaddrinfo = patched_getaddrinfo

if __name__ == "__main__":
    import sys
    for h in sys.argv[1:]:
        print(h, _dns_query(h))
