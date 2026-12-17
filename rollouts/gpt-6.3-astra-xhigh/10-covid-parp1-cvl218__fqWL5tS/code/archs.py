import requests, io, h5py, os, pathlib, sys, concurrent.futures, numpy as np
from pathlib import Path

os.chdir(Path(__file__).resolve().parent)
url = "https://s3.dev.maayanlab.cloud/archs4/files/mouse_gene_v2.5.h5"
cache = Path("/tmp/archs_range")
cache.mkdir(exist_ok=True)


class RangeFile(io.RawIOBase):
    def __init__(self):
        self.size = 38960132574
        self.pos = 0
        self.r = requests.Session()

    def seek(self, off, whence=0):
        self.pos = off + [0, self.pos, self.size][whence]
        return self.pos

    def tell(self):
        return self.pos

    def readinto(self, b):
        n = len(b)
        start = self.pos
        end = min(self.size, start + n)
        block = 65536
        buf = b""
        while start < end:
            beg = start // block * block
            stop = min(self.size, beg + block)
            path = cache / str(beg)
            if not path.exists():
                r = self.r.get(
                    url, headers={"Range": f"bytes={beg}-{stop - 1}"}, timeout=40
                )
                assert r.status_code == 206 and len(r.content) == stop - beg, (
                    r.status_code,
                    len(r.content),
                    beg,
                )
                path.write_bytes(r.content)
            buf += path.read_bytes()[start - beg : min(end, stop) - beg]
            start = stop
        b[: len(buf)] = buf
        self.pos = end
        return len(buf)


if __name__ == "__main__":
    with h5py.File(RangeFile(), "r") as f:
        print(
            list(f),
            list(f["meta"]),
            list(f["meta/samples"])[:36],
            list(f["meta/genes"]),
            flush=True,
        )
        for k in ["data/expression", "meta/samples/geo_accession", "meta/genes/symbol"]:
            if k in f:
                d = f[k]
                print(
                    k,
                    d.shape,
                    d.chunks,
                    d.dtype,
                    d.id.get_offset(),
                    d.id.get_storage_size() if k != "data/expression" else "",
                    flush=True,
                )


def prefetch(beg, end):
    beg = beg // 65536 * 65536
    end = min(38960132574, (end + 65535) // 65536 * 65536)
    if all((cache / str(i)).exists() for i in range(beg, end, 65536)):
        return
    for tryid in range(3):
        try:
            r = requests.get(
                url, headers={"Range": f"bytes={beg}-{end - 1}"}, timeout=80
            )
            assert r.status_code == 206 and len(r.content) == end - beg, (
                r.status_code,
                len(r.content),
                beg,
            )
            for i in range(beg, end, 65536):
                p = cache / str(i)
                tmp = cache / (str(i) + "." + str(os.getpid()) + ".tmp")
                tmp.write_bytes(r.content[i - beg : i - beg + 65536])
                tmp.replace(p)
            return
        except Exception as e:
            if tryid == 2:
                raise
