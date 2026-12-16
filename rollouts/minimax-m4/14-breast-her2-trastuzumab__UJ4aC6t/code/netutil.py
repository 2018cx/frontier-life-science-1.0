"""Small DNS workaround: the container's embedded resolver is unavailable,
but direct UDP DNS to public resolvers works.  Import this module before
using requests/urllib."""
import socket, struct, random, time
_DNS = ['1.1.1.1','8.8.8.8','9.9.9.9']
_cache = {}
_orig_getaddrinfo = socket.getaddrinfo

def _query(name, qtype=1, server=None):
    servers = [server] if server else _DNS
    for srv in servers:
        for attempt in range(3):
            ident = random.randrange(65536)
            msg = struct.pack('!HHHHHH', ident, 0x0100, 1, 0, 0, 0)
            for part in name.rstrip('.').split('.'):
                b = part.encode('idna')
                msg += bytes([len(b)]) + b
            msg += b'\x00' + struct.pack('!HH', qtype, 1)
            s = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
            s.settimeout(2.0)
            try:
                s.sendto(msg, (srv, 53))
                data, _ = s.recvfrom(8192)
            except Exception:
                s.close(); time.sleep(0.1); continue
            s.close()
            if len(data) < 12: continue
            rid, flags, qd, an, ns, ar = struct.unpack('!HHHHHH', data[:12])
            if rid != ident: continue
            off = 12
            # skip question
            for _ in range(qd):
                while off < len(data):
                    ln = data[off]; off += 1
                    if ln == 0: break
                    if ln & 0xC0 == 0xC0: off += 1; break
                    off += ln
                off += 4
            out=[]
            for _ in range(an):
                # name
                while off < len(data):
                    ln=data[off]
                    if ln & 0xC0 == 0xC0:
                        off += 2; break
                    off += 1
                    if ln == 0: break
                    off += ln
                if off+10>len(data): break
                typ, cls, ttl, rdlen = struct.unpack('!HHIH', data[off:off+10]); off += 10
                rd=data[off:off+rdlen]; off += rdlen
                if typ == 1 and rdlen == 4: out.append(socket.inet_ntoa(rd))
                elif typ == 28 and rdlen == 16: out.append(socket.inet_ntop(socket.AF_INET6, rd))
            if out: return out
    return []

def resolve(name):
    if name in _cache: return _cache[name]
    if name.replace('.','').isdigit(): return [name]
    ips = _query(name,1)
    if not ips:
        ips = _query(name,28)
    _cache[name]=ips
    return ips

def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    ips = resolve(host)
    if not ips:
        raise socket.gaierror(socket.EAI_NONAME, 'custom DNS lookup failed '+host)
    ans=[]
    for ip in ips:
        af = socket.AF_INET6 if ':' in ip else socket.AF_INET
        if family not in (0, socket.AF_UNSPEC, af): continue
        sockaddr=(ip,port) if af==socket.AF_INET else (ip,port,0,0)
        ans.append((af,type,proto,'',sockaddr))
    return ans or _orig_getaddrinfo(host,port,family,type,proto,flags)
socket.getaddrinfo=getaddrinfo

if __name__=='__main__':
    import sys
    for h in sys.argv[1:]: print(h, resolve(h))
