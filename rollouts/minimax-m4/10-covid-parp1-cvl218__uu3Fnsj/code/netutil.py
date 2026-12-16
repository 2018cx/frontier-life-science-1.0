"""Network helper for this container, whose local DNS resolver is unavailable.

It resolves A records through Alibaba's DNS-over-HTTPS endpoint and installs a
small socket.getaddrinfo wrapper so ordinary Python HTTP clients can be used.
The returned records are cached in memory and can be printed for provenance.
"""

from __future__ import annotations

import json
import socket
import ssl
from functools import lru_cache

DOH_IP = "223.5.5.5"
DOH_HOST = "dns.alidns.com"
_original_getaddrinfo = socket.getaddrinfo


@lru_cache(maxsize=4096)
def resolve(host: str) -> tuple[str, ...]:
    host = host.rstrip(".")
    try:
        socket.inet_aton(host)
        return (host,)
    except OSError:
        pass
    query = (
        f"GET /resolve?name={host}&type=A HTTP/1.1\r\n"
        f"Host: {DOH_HOST}\r\n"
        "Accept: application/dns-json\r\n"
        "Connection: close\r\n\r\n"
    ).encode()
    context = ssl.create_default_context()
    with socket.create_connection((DOH_IP, 443), timeout=30) as raw:
        with context.wrap_socket(raw, server_hostname=DOH_HOST) as tls:
            tls.sendall(query)
            chunks = []
            while True:
                part = tls.recv(65536)
                if not part:
                    break
                chunks.append(part)
    response = b"".join(chunks)
    body = response.split(b"\r\n\r\n", 1)[1]
    payload = json.loads(body)
    answers = tuple(
        item["data"]
        for item in payload.get("Answer", [])
        if item.get("type") == 1
    )
    if not answers:
        raise OSError(f"No A record returned for {host}: {payload}")
    return answers


def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        addresses = resolve(host)
    except Exception:
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    results = []
    for address in addresses:
        results.extend(
            _original_getaddrinfo(address, port, family, type, proto, flags)
        )
    return results


def install():
    socket.getaddrinfo = _getaddrinfo


if __name__ == "__main__":
    import sys

    for name in sys.argv[1:]:
        print(name, *resolve(name))
