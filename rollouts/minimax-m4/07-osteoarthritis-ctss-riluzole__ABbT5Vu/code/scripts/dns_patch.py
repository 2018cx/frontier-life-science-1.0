"""Resolve public hostnames through Cloudflare DNS-over-HTTPS.

The container's embedded resolver has no upstream nameserver, while direct
outbound TCP works. This module uses a direct TLS connection to 1.1.1.1 and
patches socket.getaddrinfo so Python clients can proceed.
"""
import ipaddress
import json
import socket
import ssl
from functools import lru_cache

_ORIGINAL = socket.getaddrinfo


@lru_cache(maxsize=4096)
def _resolve(host):
    request = (
        f"GET /dns-query?name={host}&type=A HTTP/1.1\r\n"
        "Host: cloudflare-dns.com\r\n"
        "Accept: application/dns-json\r\n"
        "Connection: close\r\n\r\n"
    ).encode()
    context = ssl.create_default_context()
    with socket.create_connection(("1.1.1.1", 443), timeout=20) as raw:
        with context.wrap_socket(raw, server_hostname="cloudflare-dns.com") as tls:
            tls.sendall(request)
            chunks = []
            while True:
                chunk = tls.recv(65536)
                if not chunk:
                    break
                chunks.append(chunk)
    response = b"".join(chunks)
    body = response.split(b"\r\n\r\n", 1)[1]
    if response.startswith(b"HTTP/1.1 200"):
        payload = json.loads(body)
        addresses = sorted({a["data"] for a in payload.get("Answer", []) if a.get("type") == 1})
        if addresses:
            return tuple(addresses)
    raise socket.gaierror(socket.EAI_NONAME, f"DoH returned no A record for {host}")


def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if host in ("localhost", "127.0.0.1", "::1") or not isinstance(host, str):
        return _ORIGINAL(host, port, family, type, proto, flags)
    try:
        ipaddress.ip_address(host)
        return _ORIGINAL(host, port, family, type, proto, flags)
    except ValueError:
        pass
    try:
        addresses = _resolve(host)
    except Exception:
        return _ORIGINAL(host, port, family, type, proto, flags)
    results = []
    for address in addresses:
        results.append((socket.AF_INET, socket.SOCK_STREAM if type == 0 else type, proto, "", (address, port)))
    return results


socket.getaddrinfo = _getaddrinfo
