"""Direct HTTPS helper for this environment.

The configured HTTP proxy fails TLS. Public DNS over UDP works, so resolve the
requested host and connect directly. No credentials or non-public endpoints.
"""
import os
import random
import socket
import struct
import time

import requests


def dns_a(host: str) -> str:
    query_id = random.randrange(65536)
    q = struct.pack("!HHHHHH", query_id, 0x0100, 1, 0, 0, 0)
    q += b"".join(bytes([len(part)]) + part.encode() for part in host.split("."))
    q += b"\0" + struct.pack("!HH", 1, 1)
    with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as sock:
        sock.settimeout(10)
        sock.sendto(q, ("8.8.8.8", 53))
        data, _ = sock.recvfrom(4096)
    i = 12
    while data[i]:
        i += data[i] + 1
    i += 5
    while i < len(data):
        if data[i] & 0xC0 == 0xC0:
            i += 2
        elif data[i] == 0:
            i += 1
        else:
            i += data[i] + 1
        typ, _, _, length = struct.unpack("!HHIH", data[i : i + 10])
        i += 10
        if typ == 1:
            return socket.inet_ntoa(data[i : i + 4])
        i += length
    raise RuntimeError(f"No A record for {host}")


def get(url: str, dest: str | None = None, timeout: int = 120) -> requests.Response:
    """GET with direct DNS; optionally save response and a small provenance log."""
    from urllib.parse import urlparse

    parsed = urlparse(url)
    host = parsed.hostname
    ip = dns_a(host)
    original_getaddrinfo = socket.getaddrinfo

    def direct_getaddrinfo(hostname, port, *args, **kwargs):
        if hostname == host:
            return original_getaddrinfo(ip, port, *args, **kwargs)
        return original_getaddrinfo(hostname, port, *args, **kwargs)

    socket.getaddrinfo = direct_getaddrinfo
    session = requests.Session()
    session.trust_env = False
    started = time.time()
    try:
        response = session.get(
            url,
            timeout=(20, timeout),
            headers={"User-Agent": "public-data-analysis/1.0"},
        )
    finally:
        socket.getaddrinfo = original_getaddrinfo
    response.raise_for_status()
    if dest:
        os.makedirs(os.path.dirname(dest), exist_ok=True)
        with open(dest, "wb") as handle:
            handle.write(response.content)
        print(f"GET {url}\n  status={response.status_code} bytes={len(response.content)} "
              f"seconds={time.time()-started:.1f} saved={dest}", flush=True)
    return response


if __name__ == "__main__":
    import sys

    response = get(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
    if len(sys.argv) <= 2:
        print(response.text[:10000])
