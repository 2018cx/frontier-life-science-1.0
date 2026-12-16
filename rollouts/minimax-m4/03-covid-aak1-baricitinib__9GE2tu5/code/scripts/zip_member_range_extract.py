#!/usr/bin/env python3
"""Robustly extract selected members from a remote ZIP using HTTP ranges."""
import hashlib, json, os, struct, sys, time, zlib
sys.path.insert(0, '/app/analysis/scripts')
import fetch  # DNS patch
import requests
sys.path.insert(0, '/app/analysis/vendor')
from remotezip import RemoteZip

url, outdir, *members = sys.argv[1:]
os.makedirs(outdir, exist_ok=True)
CHUNK = 512_000

def get_range(start, end):
    expected = end - start + 1
    for attempt in range(8):
        try:
            r = requests.get(url, headers={'Range': f'bytes={start}-{end}', 'User-Agent': 'AAK1-public-data-reanalysis/1.0'}, timeout=(15, 120))
            if r.status_code != 206:
                raise RuntimeError(f'HTTP {r.status_code}')
            if len(r.content) != expected:
                raise RuntimeError(f'range length {len(r.content)} != {expected}')
            return r.content
        except Exception as exc:
            if attempt == 7:
                raise
            time.sleep(1.5 * (attempt + 1))

with RemoteZip(url) as z:
    infos = {i.filename: i for i in z.infolist()}
for member in members:
    info = infos[member]
    header = get_range(info.header_offset, info.header_offset + 29)
    sig, ver, flags, method, mtime, mdate, crc, csize, usize, nlen, xlen = struct.unpack('<IHHHHHIIIHH', header)
    if sig != 0x04034B50:
        raise RuntimeError(f'bad local header for {member}')
    data_start = info.header_offset + 30 + nlen + xlen
    compressed = bytearray()
    pos = data_start
    end = data_start + info.compress_size - 1
    while pos <= end:
        stop = min(pos + CHUNK - 1, end)
        compressed.extend(get_range(pos, stop))
        pos = stop + 1
    if method == 0:
        data = bytes(compressed)
    elif method == 8:
        data = zlib.decompressobj(-15).decompress(bytes(compressed))
    else:
        raise RuntimeError(f'unsupported compression method {method}')
    if len(data) != info.file_size or (zlib.crc32(data) & 0xffffffff) != info.CRC:
        raise RuntimeError(f'CRC/size mismatch for {member}')
    out = os.path.join(outdir, os.path.basename(member))
    with open(out, 'wb') as handle:
        handle.write(data)
    rec = {'url': url, 'zip_member': member, 'output': os.path.abspath(out), 'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(), 'downloaded_utc': time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime()), 'method': 'ZIP central directory plus chunked HTTP byte ranges; CRC32 verified'}
    print(json.dumps(rec, sort_keys=True))
    with open('/app/analysis/logs/download_manifest.jsonl', 'a') as handle:
        handle.write(json.dumps(rec, sort_keys=True) + '\n')
