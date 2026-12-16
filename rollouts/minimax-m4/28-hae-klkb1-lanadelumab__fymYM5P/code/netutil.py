"""Minimal DNS + HTTP helpers for a container whose embedded resolver returns NXDOMAIN.
Public DNS is used only to resolve hosts; TLS verification remains enabled.
"""
import functools, socket, struct, random, time
from urllib.parse import urlsplit
import requests

SERVERS = [("8.8.8.8", 53), ("1.1.1.1", 53)]

def _query(name, qtype=1, timeout=4.0):
    ident = random.randrange(65536)
    q = struct.pack("!HHHHHH", ident, 0x0100, 1, 0, 0, 0)
    for label in name.rstrip('.').split('.'):
        q += bytes([len(label)]) + label.encode()
    q += b"\0" + struct.pack("!HH", qtype, 1)
    last = None
    for server in SERVERS:
        s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
        s.settimeout(timeout)
        try:
            s.sendto(q, server)
            data, _ = s.recvfrom(65535)
            if len(data) < 12:
                raise RuntimeError("short DNS response")
            rid, flags, qd, an, ns, ar = struct.unpack("!HHHHHH", data[:12])
            if rid != ident or not (flags & 0x8000):
                raise RuntimeError("bad DNS response")
            pos = 12
            for _ in range(qd):
                while True:
                    ln = data[pos]; pos += 1
                    if ln == 0: break
                    if ln & 0xC0: pos += 1; break
                    pos += ln
                pos += 4
            answers = []
            def decode_name(p):
                labels=[]; jumps=0
                while True:
                    ln=data[p]
                    if ln == 0:
                        p += 1; break
                    if ln & 0xC0 == 0xC0:
                        ptr=((ln & 0x3f)<<8)|data[p+1]
                        p += 2
                        sub, _ = decode_name(ptr)
                        labels.extend(sub); break
                    p += 1; labels.append(data[p:p+ln].decode()); p += ln
                return labels, p
            for _ in range(an):
                owner, pos = decode_name(pos)
                typ, cls, ttl, rdlen = struct.unpack("!HHIH", data[pos:pos+10]); pos += 10
                rdata=data[pos:pos+rdlen]; end=pos+rdlen
                if typ == 1 and rdlen == 4:
                    answers.append(("A", ".".join(owner), socket.inet_ntoa(rdata), ttl))
                elif typ == 5:
                    labels, _ = decode_name(pos)
                    answers.append(("CNAME", ".".join(owner), ".".join(labels), ttl))
                elif typ == 28 and rdlen == 16:
                    answers.append(("AAAA", ".".join(owner), socket.inet_ntop(socket.AF_INET6, rdata), ttl))
                pos=end
            return answers
        except Exception as e:
            last=e
        finally:
            s.close()
    raise RuntimeError(f"DNS failed for {name}: {last}")

@functools.lru_cache(maxsize=4096)
def resolve(host):
    host = host.rstrip('.').lower()
    try:
        socket.inet_aton(host); return [host]
    except OSError:
        pass
    seen=set(); queue=[host]; out=[]
    while queue:
        name=queue.pop(0)
        if name in seen: continue
        seen.add(name)
        ans=_query(name,1)
        for typ,owner,value,ttl in ans:
            if typ=="A": out.append(value)
            elif typ=="CNAME": queue.append(value)
    out=list(dict.fromkeys(out))
    if not out:
        raise socket.gaierror(socket.EAI_NONAME, f"no A record for {host}")
    return out

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    ips=resolve(host)
    result=[]
    for ip in ips:
        if family not in (0, socket.AF_INET, socket.AF_UNSPEC): continue
        result.append((socket.AF_INET, socket.SOCK_STREAM, 6, '', (ip, port)))
    if not result:
        raise socket.gaierror(socket.EAI_NONAME, f"no address for {host}")
    return result

def enable():
    socket.getaddrinfo=getaddrinfo

def get(url, **kwargs):
    enable()
    kwargs.setdefault('timeout', 120)
    return requests.get(url, **kwargs)

def post(url, **kwargs):
    enable()
    kwargs.setdefault('timeout', 120)
    return requests.post(url, **kwargs)

if __name__ == '__main__':
    import sys
    for h in sys.argv[1:]: print(h, *resolve(h))
