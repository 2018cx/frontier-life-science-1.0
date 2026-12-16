"""Resolve public hostnames through a DNS server when /etc/resolv.conf is empty."""
import os
import random
import socket
import struct

_ORIGINAL_GETADDRINFO = socket.getaddrinfo


def _name(data, offset):
    labels = []
    jumped = False
    end = None
    while True:
        n = data[offset]
        if n & 0xC0 == 0xC0:
            pointer = ((n & 0x3F) << 8) | data[offset + 1]
            if not jumped:
                end = offset + 2
            offset = pointer
            jumped = True
            continue
        offset += 1
        if n == 0:
            break
        labels.append(data[offset:offset + n].decode())
        offset += n
    return ".".join(labels), end if jumped else offset


def resolve_a(host, server=("1.1.1.1", 53)):
    token = random.randrange(65536)
    labels = b"".join(bytes([len(x)]) + x.encode() for x in host.rstrip(".").split("."))
    packet = struct.pack("!HHHHHH", token, 0x0100, 1, 0, 0, 0) + labels + b"\0"
    packet += struct.pack("!HH", 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(5)
    sock.sendto(packet, server)
    data, _ = sock.recvfrom(65535)
    ident, flags, questions, answers, _, _ = struct.unpack("!HHHHHH", data[:12])
    if ident != token or flags & 15:
        raise OSError(f"DNS failure resolving {host}: rcode={flags & 15}")
    offset = 12
    for _ in range(questions):
        _, offset = _name(data, offset)
        offset += 4
    addresses = []
    cnames = []
    for _ in range(answers):
        _, offset = _name(data, offset)
        kind, cls, ttl, length = struct.unpack("!HHIH", data[offset:offset + 10])
        offset += 10
        body = data[offset:offset + length]
        if kind == 1 and length == 4:
            addresses.append(socket.inet_ntoa(body))
        elif kind == 5:
            cnames.append(_name(data, offset)[0])
        offset += length
    if not addresses and cnames:
        return resolve_a(cnames[0], server)
    if not addresses:
        raise OSError(f"No A record for {host}")
    return addresses


def _getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    if (host is None or host in ("localhost", "127.0.0.1") or
            host.endswith(".local") or host.replace(".", "").isdigit()):
        return _ORIGINAL_GETADDRINFO(host, port, family, type, proto, flags)
    try:
        return _ORIGINAL_GETADDRINFO(host, port, family, type, proto, flags)
    except socket.gaierror:
        addresses = resolve_a(host)
        out = []
        for address in addresses:
            for socktype in ([type] if type else [socket.SOCK_STREAM, socket.SOCK_DGRAM]):
                sockproto = proto or (socket.IPPROTO_TCP if socktype == socket.SOCK_STREAM else socket.IPPROTO_UDP)
                out.append((socket.AF_INET, socktype, sockproto, "", (address, int(port or 0))))
        return out


def install():
    if os.environ.get("ANALYSIS_DNS_PATCH") != "1":
        socket.getaddrinfo = _getaddrinfo
        os.environ["ANALYSIS_DNS_PATCH"] = "1"
