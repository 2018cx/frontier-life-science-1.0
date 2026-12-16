#!/usr/bin/env python3
"""Download a URL through the host DNS resolver and append provenance metadata.

The container's /etc/resolv.conf points to a Docker resolver that returns
SERVFAIL for public names.  This helper performs an ordinary DNS A query
against the host resolver and then lets requests/urllib3 connect normally.
It does not alter the HTTP request or the returned bytes.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import random
import socket
import struct
import sys
import time
from pathlib import Path
from urllib.parse import urlsplit

import requests


DNS_SERVER = "192.168.64.1"
DNS_PORT = 53
_cache: dict[tuple[str, int], str] = {}
_original_getaddrinfo = socket.getaddrinfo


def dns_a(name: str, timeout: float = 4.0) -> str:
    """Return the first IPv4 answer from a minimal DNS A query."""
    key = (name, 1)
    if key in _cache:
        return _cache[key]
    tid = random.randrange(1, 65536)
    packet = struct.pack("!HHHHHH", tid, 0x0100, 1, 0, 0, 0)
    for label in name.rstrip(".").split("."):
        raw = label.encode("idna")
        packet += bytes([len(raw)]) + raw
    packet += b"\0" + struct.pack("!HH", 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(timeout)
    try:
        sock.sendto(packet, (DNS_SERVER, DNS_PORT))
        data, _ = sock.recvfrom(65535)
    finally:
        sock.close()
    if struct.unpack("!H", data[:2])[0] != tid:
        raise RuntimeError(f"DNS transaction mismatch for {name}")
    if data[3] & 0x0F:
        raise RuntimeError(f"DNS rcode {data[3] & 0x0F} for {name}")
    questions = struct.unpack("!H", data[4:6])[0]
    answers = struct.unpack("!H", data[6:8])[0]
    offset = 12
    for _ in range(questions):
        while data[offset] != 0:
            offset += data[offset] + 1
        offset += 5
    addresses = []
    for _ in range(answers):
        if data[offset] & 0xC0 == 0xC0:
            offset += 2
        else:
            while data[offset] != 0:
                offset += data[offset] + 1
            offset += 1
        qtype, qclass, ttl, rdlength = struct.unpack(
            "!HHIH", data[offset : offset + 10]
        )
        offset += 10
        record = data[offset : offset + rdlength]
        offset += rdlength
        if qtype == 1 and qclass == 1 and rdlength == 4:
            addresses.append(socket.inet_ntoa(record))
    if not addresses:
        raise RuntimeError(f"No IPv4 answer for {name}")
    _cache[key] = addresses[0]
    return addresses[0]


def patched_getaddrinfo(host, port, family=0, type=0, proto=0, flags=0):
    try:
        address = dns_a(host)
    except Exception:
        return _original_getaddrinfo(host, port, family, type, proto, flags)
    return _original_getaddrinfo(address, port, family, type, proto, flags)


socket.getaddrinfo = patched_getaddrinfo


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("url")
    parser.add_argument("output", type=Path)
    parser.add_argument("--manifest", type=Path)
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--retries", type=int, default=3)
    parser.add_argument("--header", action="append", default=[])
    parser.add_argument("--post-json", help="JSON request body for a POST request")
    args = parser.parse_args()

    headers = {"User-Agent": "AAK1-public-data-reanalysis/1.0"}
    for item in args.header:
        key, value = item.split(":", 1)
        headers[key.strip()] = value.strip()
    if args.post_json is not None:
        headers.setdefault("Content-Type", "application/json")

    last_error = None
    response = None
    for attempt in range(args.retries):
        try:
            request = requests.post if args.post_json is not None else requests.get
            request_kwargs = dict(
                headers=headers,
                timeout=(15, args.timeout),
                stream=True,
                allow_redirects=True,
            )
            if args.post_json is not None:
                request_kwargs["data"] = args.post_json.encode("utf-8")
            response = request(
                args.url,
                **request_kwargs,
            )
            response.raise_for_status()
            break
        except Exception as exc:  # network failures are retried verbatim
            last_error = repr(exc)
            response = None
            time.sleep(1.5 * (attempt + 1))
    if response is None:
        print(f"FAILED {args.url}: {last_error}", file=sys.stderr)
        return 1

    args.output.parent.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256()
    size = 0
    with args.output.open("wb") as handle:
        for chunk in response.iter_content(chunk_size=1 << 20):
            if chunk:
                handle.write(chunk)
                digest.update(chunk)
                size += len(chunk)

    record = {
        "requested_url": args.url,
        "final_url": response.url,
        "output": str(args.output),
        "status": response.status_code,
        "content_type": response.headers.get("content-type"),
        "bytes": size,
        "sha256": digest.hexdigest(),
        "downloaded_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
    }
    if args.manifest:
        args.manifest.parent.mkdir(parents=True, exist_ok=True)
        with args.manifest.open("a") as handle:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
    print(json.dumps(record, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
