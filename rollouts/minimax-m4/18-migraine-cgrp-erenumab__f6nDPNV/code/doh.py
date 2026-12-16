"""Resolve DNS through Cloudflare DNS-over-HTTPS.

The container's embedded resolver intermittently returns SERVFAIL even though
outbound HTTPS works.  Importing this module replaces socket.getaddrinfo with a
cached DoH resolver so ordinary Python clients can use their normal URLs.
"""
import json
import socket
import urllib.parse
import urllib.request

_original_getaddrinfo = socket.getaddrinfo
_cache = {}


def _doh(host):
    if host in _cache:
        return _cache[host]
    url = "https://1.1.1.1/dns-query?" + urllib.parse.urlencode(
        {"name": host, "type": "A"}
    )
    request = urllib.request.Request(
        url,
        headers={"accept": "application/dns-json", "user-agent": "research/1.0"},
    )
    with urllib.request.urlopen(request, timeout=30) as response:
        payload = json.load(response)
    addresses = [
        answer["data"]
        for answer in payload.get("Answer", [])
        if answer.get("type") == 1
    ]
    if not addresses:
        raise socket.gaierror(socket.EAI_NONAME, f"DoH found no A record for {host}")
    _cache[host] = addresses
    return addresses


def getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    except socket.gaierror:
        if family not in (0, socket.AF_INET):
            raise
        return [
            (socket.AF_INET, type or socket.SOCK_STREAM, proto, "", (address, port))
            for address in _doh(host)
        ]


socket.getaddrinfo = getaddrinfo
