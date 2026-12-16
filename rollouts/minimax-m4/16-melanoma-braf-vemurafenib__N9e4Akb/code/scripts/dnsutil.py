"""Resolve public hostnames through Google DNS-over-HTTPS when container DNS is unavailable.

The downloaded scientific files are still fetched from their original HTTPS origins;
this only supplies the IP address for the TLS connection.  TLS certificate validation
remains enabled in requests/curl.
"""
import functools
import ipaddress
import json
import socket
import subprocess
import urllib.parse

_ORIGINAL_GETADDRINFO = socket.getaddrinfo
_cache = {}


def resolve_a(host):
    try:
        ipaddress.ip_address(host)
        return [host]
    except ValueError:
        pass
    if host in _cache:
        return _cache[host]
    query = urllib.parse.quote(host, safe="")
    cmd = [
        "curl", "-sS", "--max-time", "20",
        "--resolve", "dns.google:443:8.8.8.8",
        f"https://dns.google/resolve?name={query}&type=A",
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise OSError(f"DoH lookup failed for {host}: {result.stderr.strip()}")
    payload = json.loads(result.stdout)
    addresses = [x["data"] for x in payload.get("Answer", []) if x.get("type") == 1]
    if not addresses:
        raise OSError(f"No A record returned for {host}: {payload}")
    _cache[host] = addresses
    return addresses


def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        addresses = resolve_a(host)
    except (ValueError, OSError):
        return _ORIGINAL_GETADDRINFO(host, port, family, type, proto, flags)
    out = []
    for address in addresses:
        out.extend(_ORIGINAL_GETADDRINFO(address, port, family, type, proto, flags))
    return out


socket.getaddrinfo = _getaddrinfo
