from fetch import *
from pathlib import Path
import gzip, shutil

# Range-retrieval fallback for large files with interrupted transfers
fname = "sra.exon_sums.SRP151309.G029.gz"
p = raw / fname
tmp = raw / (fname + ".tmp")
url = (
    "https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/exon_sums/09/SRP151309/"
    + fname
)
if not p.exists():
    n = 67319463
    chunk = 2500000
    start = (tmp.stat().st_size // chunk) * chunk if tmp.exists() else 0

    def grab(a):
        dest = raw / (fname + "." + str(a))
        b = min(n - 1, a + chunk - 1)
        for t in range(3):
            try:
                r = requests.get(url, headers={"Range": f"bytes={a}-{b}"}, timeout=75)
                assert r.status_code == 206 and len(r.content) == b - a + 1, (
                    r.status_code,
                    len(r.content),
                )
                dest.write_bytes(r.content)
                return dest
            except Exception as e:
                if t == 2:
                    raise

    with cf.ThreadPoolExecutor(6) as ex:
        arr = list(ex.map(grab, range(start, n, chunk)))
    with open(raw / "exons.part", "wb") as o:
        if start:
            o.write((tmp if tmp.exists() else p).open("rb").read(start))
        for f in arr:
            o.write(f.read_bytes())
            f.unlink()
    with gzip.open(raw / "exons.part") as f:
        while f.read(1000000):
            pass
    (raw / "exons.part").rename(p)
    print(p, p.stat().st_size)
    with open("/app/analysis/logs/urls.tsv", "a") as f:
        f.write(f"{p.name}\t{url}\t{n}\n")
