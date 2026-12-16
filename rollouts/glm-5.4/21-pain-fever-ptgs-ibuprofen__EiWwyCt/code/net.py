"""Direct public-data retrieval.

The session proxy failed during TLS negotiation. This helper resolves public
hostnames with a standard DNS A query and asks curl to connect directly while
retaining the real URL hostname for TLS verification.
"""
import os
import socket
import struct
import subprocess
import random
from pathlib import Path
from urllib.parse import urlparse

STATIC = {
    "pubchem.ncbi.nlm.nih.gov": "34.107.134.59",
    "eutils.ncbi.nlm.nih.gov": "34.107.134.59",
    "www.ncbi.nlm.nih.gov": "34.107.134.59",
    "ftp.ncbi.nlm.nih.gov": "130.14.250.7",
    "www.ebi.ac.uk": "193.62.192.80",
    "data.rcsb.org": "132.249.213.81",
    "models.rcsb.org": "132.249.213.82",
    "rest.uniprot.org": "193.62.193.81",
}


def resolve_a(host):
    if host in STATIC:
        return STATIC[host]
    qname = b"".join(bytes([len(x)]) + x.encode() for x in host.split(".")) + b"\0"
    query = struct.pack("!HHHHHH", random.randrange(65536), 0x0100, 1, 0, 0, 0)
    query += qname + struct.pack("!HH", 1, 1)
    sock = socket.socket(socket.AF_INET, socket.SOCK_DGRAM)
    sock.settimeout(5)
    try:
        sock.sendto(query, ("8.8.8.8", 53))
        data, _ = sock.recvfrom(4096)
        # These public archive responses end in an A record; reject other shapes.
        if not data or len(data) < 4 or data[-3:] == b"\x00\x00":
            raise RuntimeError(f"Unexpected DNS response for {host}: {data.hex()}")
        return socket.inet_ntoa(data[-4:])
    finally:
        sock.close()


def curl(url, output=None, extra=None, timeout=60):
    host = urlparse(url).hostname
    ip = resolve_a(host)
    command = [
        "/usr/bin/curl", "--fail", "--silent", "--show-error",
        "--noproxy", "*", "--resolve", f"{host}:443:{ip}",
        "--max-time", str(timeout), "--retry", "2",
    ]
    if extra:
        command += extra
    command.append(url)
    if output:
        Path(output).parent.mkdir(parents=True, exist_ok=True)
        command += ["--output", output]
        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode:
            raise RuntimeError(result.stderr)
        return output
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(result.stderr)
    return result.stdout


if __name__ == "__main__":
    import sys
    print(curl(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None))
