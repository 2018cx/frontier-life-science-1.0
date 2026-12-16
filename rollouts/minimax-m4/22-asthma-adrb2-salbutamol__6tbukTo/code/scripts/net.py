#!/usr/bin/env python3
"""Small DNS-over-HTTPS resolver patch for this environment.

The container's glibc resolver has no external nameserver, while direct
network access works.  Importing this module patches socket.getaddrinfo so
requests/urllib can use ordinary hostnames while retaining TLS hostname
verification.
"""
import json
import socket
import subprocess
from urllib.parse import urlsplit

_original_getaddrinfo = socket.getaddrinfo
_cache = {}


def _resolve(host):
    if host in _cache:
        return _cache[host]
    cmd = [
        "curl", "-sS", "--max-time", "30",
        "--resolve", "cloudflare-dns.com:443:1.1.1.1",
        "--header", "accept: application/dns-json",
        f"https://cloudflare-dns.com/dns-query?name={host}&type=A",
    ]
    payload = subprocess.run(cmd, check=True, capture_output=True, text=True).stdout
    answers = json.loads(payload).get("Answer", [])
    ips = [a["data"] for a in answers if a.get("type") == 1]
    if not ips:
        raise OSError(f"DNS-over-HTTPS returned no A record for {host}")
    _cache[host] = ips
    return ips


def _patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        socket.inet_aton(host)
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    except OSError:
        pass
    if host in {"localhost", "127.0.0.1", "::1"}:
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    ips = _resolve(host)
    out = []
    for ip in ips:
        out.extend(_original_getaddrinfo(ip, port, family, type, proto, flags))
    return out


socket.getaddrinfo = _patched_getaddrinfo


def get(url, **kwargs):
    import requests
    kwargs.setdefault("timeout", 120)
    response = requests.get(url, **kwargs)
    response.raise_for_status()
    return response


def download(url, path, **kwargs):
    response = get(url, **kwargs)
    with open(path, "wb") as handle:
        handle.write(response.content)
    return response


if __name__ == "__main__":
    import sys
    url, path = sys.argv[1:3]
    r = download(url, path)
    print(r.status_code, len(r.content), path)
