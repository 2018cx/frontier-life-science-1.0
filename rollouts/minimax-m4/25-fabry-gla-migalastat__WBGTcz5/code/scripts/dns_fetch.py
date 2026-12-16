#!/usr/bin/env python3
"""Fetch a URL while bypassing the broken container DNS stub.

The container's 127.0.0.11 resolver fails, but UDP DNS to public resolvers works.
This helper resolves A records itself, records the answer, and invokes curl with
--resolve so TLS hostname verification still uses the requested hostname.
"""
import argparse, json, random, socket, struct, subprocess, sys, time

def encode_name(name):
    return b''.join(bytes([len(x)]) + x.encode() for x in name.rstrip('.').split('.')) + b'\0'

def resolve(name, server='1.1.1.1', timeout=5):
    qid = random.randrange(65536)
    query = struct.pack('!HHHHHH', qid, 0x0100, 1, 0, 0, 0) + encode_name(name) + struct.pack('!HH', 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(timeout)
    sock.sendto(query, (server, 53))
    data, _ = sock.recvfrom(65535)
    if struct.unpack('!H', data[:2])[0] != qid:
        raise RuntimeError('DNS transaction ID mismatch')
    flags, qd, an, ns, ar = struct.unpack('!HHHHH', data[2:12])
    if flags & 0x000f:
        raise RuntimeError(f'DNS error {flags & 0xf}')
    off = 12
    for _ in range(qd):
        while data[off]: off += data[off] + 1
        off += 5
    answers = []
    for _ in range(an):
        if data[off] & 0xc0 == 0xc0:
            off += 2
        else:
            while data[off]: off += data[off] + 1
            off += 1
        typ, cls, ttl, rdlen = struct.unpack('!HHIH', data[off:off+10]); off += 10
        rdata = data[off:off+rdlen]
        if typ == 1 and cls == 1 and rdlen == 4:
            answers.append(socket.inet_ntop(socket.AF_INET, rdata))
        off += rdlen
    if not answers:
        raise RuntimeError(f'No A records for {name}')
    return answers

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('url')
    ap.add_argument('-o','--output')
    ap.add_argument('--server', default='1.1.1.1')
    ap.add_argument('--insecure', action='store_true')
    ap.add_argument('--header', action='append', default=[])
    ap.add_argument('--data', help='POST body; implies POST')
    ap.add_argument('--max-time', type=int, default=600)
    a = ap.parse_args()
    from urllib.parse import urlsplit
    u = urlsplit(a.url)
    host = u.hostname
    port = u.port or (443 if u.scheme == 'https' else 80)
    errors = []
    ips = None
    for server in [a.server, '8.8.8.8', '9.9.9.9', '208.67.222.222']:
        for _ in range(3):
            try:
                ips = resolve(host, server)
                break
            except Exception as exc:
                errors.append(f'{server}: {exc!r}')
                time.sleep(0.2)
        if ips:
            break
    if not ips:
        raise RuntimeError('DNS resolution failed: ' + '; '.join(errors))
    cmd = ['curl', '--silent', '--show-error', '--location', '--fail', '--max-time', str(a.max_time),
           '--resolve', f'{host}:{port}:{ips[0]}']
    if a.insecure: cmd.append('--insecure')
    for h in a.header: cmd += ['--header', h]
    if a.data is not None: cmd += ['--data', a.data]
    if a.output: cmd += ['--output', a.output]
    cmd.append(a.url)
    proc = None
    for attempt in range(4):
        proc = subprocess.run(cmd)
        if proc.returncode == 0:
            break
        time.sleep(1.0 * (attempt + 1))
    print(json.dumps({'url':a.url,'host':host,'resolved_ip':ips[0],'returncode':proc.returncode}), file=sys.stderr)
    sys.exit(proc.returncode)

if __name__ == '__main__':
    main()
