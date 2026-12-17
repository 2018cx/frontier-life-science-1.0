# Retrieve only MaxQuant tables from the large remote ZIP using byte offsets in its central directory
import requests, zipfile, struct, io, os, zlib, concurrent.futures as cf, sys, hashlib
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
drug = sys.argv[1] if len(sys.argv) > 1 else "Baricitinib"
url = f"https://ftp.ebi.ac.uk/pride-archive/2017/12/PXD005336/{drug}_txt.zip"


def part(a, b):
    for j in range(8):
        try:
            r = requests.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=30)
            assert r.status_code == 206 and (not a or len(r.content) == b + 1 - a)
            return r.content
        except Exception as ex:
            print("retry", a, b, ex, flush=True)
    raise RuntimeError("Range failed")


tail = part("", 32768)
z = zipfile.ZipFile(io.BytesIO(tail))
offs = struct.unpack_from("<I", tail, tail.rfind(b"PK\x05\x06") + 16)[0] - z.start_dir
for i in z.infolist():
    print(i.filename, i.compress_size, flush=True)
for i in z.infolist():
    name = i.filename.split("/")[-1]
    if name not in (
        "proteinGroups.txt",
        "peptides.txt",
        "summary.txt",
        "parameters.txt",
        "evidence.txt",
    ) or (drug != "Baricitinib" and name not in ("proteinGroups.txt", "summary.txt")):
        continue
    dest = Path("raw") / (drug + "_" + name)
    if dest.exists() or dest.with_suffix(".txt.gz").exists():
        continue
    start = i.header_offset + offs
    h = part(start, start + 100)
    assert h[:4] == b"PK\x03\x04"
    start += 30 + sum(struct.unpack_from("<HH", h, 26))
    end = start + i.compress_size
    step = 1024 * 1024
    with cf.ThreadPoolExecutor(5) as pool:
        raw = b"".join(
            pool.map(lambda a: part(a, min(a + step, end) - 1), range(start, end, step))
        )
    dat = zlib.decompress(raw, -15)
    assert zlib.crc32(dat) == i.CRC
    dest.write_bytes(dat)
    print("verified", dest, len(dat), hashlib.sha256(dat).hexdigest(), flush=True)
