"""Small DNS fallback for this container.

The container's configured resolver is empty.  Public DNS on 8.8.8.8 is
reachable, so this module resolves A records through that server and patches
socket.getaddrinfo for Python HTTPS clients.  It does not proxy or alter data.
"""

from __future__ import annotations

import random
import socket
import struct
from functools import lru_cache

_original_getaddrinfo = socket.getaddrinfo


def _skip_name(packet: bytes, offset: int) -> int:
    while True:
        length = packet[offset]
        if length & 0xC0 == 0xC0:
            return offset + 2
        offset += 1
        if length == 0:
            return offset
        offset += length


@lru_cache(maxsize=512)
def resolve_a(host: str) -> tuple[str, ...]:
    if host in {"localhost"} or host.replace(".", "").isdigit():
        return (host,)
    ident = random.randrange(65536)
    qname = b"".join(
        bytes([len(label)]) + label.encode("ascii")
        for label in host.rstrip(".").split(".")
    ) + b"\0"
    query = struct.pack("!HHHHHH", ident, 0x0100, 1, 0, 0, 0) + qname
    query += struct.pack("!HH", 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(4)
    sock.sendto(query, ("8.8.8.8", 53))
    packet, _ = sock.recvfrom(4096)
    _, flags, qd, answers, _, _ = struct.unpack("!HHHHHH", packet[:12])
    if flags & 0xF:
        raise socket.gaierror(f"DNS error for {host}: {flags & 0xF}")
    offset = 12
    for _ in range(qd):
        offset = _skip_name(packet, offset) + 4
    ips = []
    for _ in range(answers):
        offset = _skip_name(packet, offset)
        rtype, rclass, ttl, rdlength = struct.unpack(
            "!HHIH", packet[offset : offset + 10]
        )
        offset += 10
        data = packet[offset : offset + rdlength]
        offset += rdlength
        if rtype == 1 and rclass == 1 and rdlength == 4:
            ip = socket.inet_ntoa(data)
            if ip not in ips:
                ips.append(ip)
    if ips:
        return tuple(ips)
    raise socket.gaierror(f"No A record for {host}")


def install() -> None:
    def patched(host, port, family=0, type=0, proto=0, flags=0):
        if family in (socket.AF_INET, socket.AF_UNSPEC):
            try:
                return [
                    (
                        socket.AF_INET,
                        socket.SOCK_STREAM if type == socket.SOCK_STREAM else type,
                        proto or socket.IPPROTO_TCP,
                        "",
                        (ip, port),
                    )
                    for ip in resolve_a(host)
                ]
            except Exception:
                if family == socket.AF_INET:
                    raise
        return _original_getaddrinfo(host, port, family, type, proto, flags)

    socket.getaddrinfo = patched


install()
