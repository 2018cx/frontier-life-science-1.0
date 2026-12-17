# Recover last member of nested tar.gz download by resynchronizing deflate, then verify inner gzip CRC
from pathlib import Path
import re, requests, zlib, numpy as np

s = Path("/tmp/pend")
url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE208nnn/GSE208240/suppl/GSE208240_CRISPRi_perturbseq_sarscov2_filtered.tar.gz"
if not s.exists():
    s.write_bytes(requests.get(url, headers={"Range": "bytes=-1500000"}).content)
s = s.read_bytes()
u = np.frombuffer(s, np.uint8)
dic = bytes(32768)
for k in range(8):
    a = bytes((u[:-1] >> k) | (u[1:] << (8 - k)))
    b = np.frombuffer(a, np.uint8)
    offs = (
        np.where(((b[1:-3] ^ b[3:-1]) == 255) & ((b[2:-2] ^ b[4:]) == 255))[0]
        if k == 0
        else []
    )
    for pos in list(offs) + list(np.where((b[:1060000] & 7) == 4)[0][::2]):
        try:
            obj = zlib.decompressobj(-15, zdict=dic)
            t = obj.decompress(
                a[pos : pos + 7000]
                if k or pos not in offs
                else b"\0" + a[pos + 1 : pos + 7000]
            )
            if len(t) < 5000:
                continue
            t += obj.decompress(a[pos + 7000 :])
            for m in re.finditer(b"\x1f\x8b\x08", t):
                x = zlib.decompress(t[m.start() :], 31)
                print(k, pos, m.start(), x[:70], len(x))
                Path(__file__).resolve().parent.joinpath(
                    "raw/GSE208240_features.tsv"
                ).write_bytes(x)
                quit()
        except zlib.error:
            pass
