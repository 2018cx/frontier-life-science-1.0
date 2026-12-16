"""Small DNS client used because the container's configured resolver is absent.

This only restores ordinary public name lookup through 1.1.1.1; all HTTP
requests still use the normal HTTPS clients and certificate validation.
"""

import os
import socket
import struct


def _skip_name(packet, offset):
    while True:
        length = packet[offset]
        if length & 0xC0 == 0xC0:
            return offset + 2
        if length == 0:
            return offset + 1
        offset += 1 + length


def resolve_a(name, server=("1.1.1.1", 53)):
    if os.environ.get("NO_DNS_FIX"):
        return socket.getaddrinfo(name, None, socket.AF_INET)
    try:
        socket.inet_aton(name)
        return socket.getaddrinfo(name, None, socket.AF_INET)
    except OSError:
        pass
    transaction = int.from_bytes(os.urandom(2), "big")
    question = b"".join(bytes([len(part)]) + part.encode() for part in name.rstrip(".").split(".")) + b"\0"
    query = struct.pack("!HHHHHH", transaction, 0x0100, 1, 0, 0, 0) + question + struct.pack("!HH", 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(4)
    sock.sendto(query, server)
    packet, _ = sock.recvfrom(4096)
    _, flags, qd, an, _, _ = struct.unpack("!HHHHHH", packet[:12])
    if flags & 0xF:
        raise socket.gaierror("DNS lookup failed for " + name)
    pos = 12
    for _ in range(qd):
        pos = _skip_name(packet, pos) + 4
    addresses = []
    for _ in range(an):
        pos = _skip_name(packet, pos)
        rtype, rclass, _, length = struct.unpack("!HHIH", packet[pos:pos + 10])
        pos += 10
        if rtype == 1 and length == 4:
            addresses.append(socket.inet_ntoa(packet[pos:pos + 4]))
        pos += length
    if not addresses:
        raise socket.gaierror("No IPv4 address for " + name)
    return [(socket.AF_INET, socket.SOCK_STREAM, 6, "", (address, 0)) for address in addresses]


_original_getaddrinfo = socket.getaddrinfo


def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if family in (0, socket.AF_INET) and isinstance(host, str):
        result = resolve_a(host)
        return [(af, st if not type else type, pr if not proto else proto, cn,
                 (address, port)) for af, st, pr, cn, (address, _) in result]
    return _original_getaddrinfo(host, port, family, type, proto, flags)


socket.getaddrinfo = _getaddrinfo
