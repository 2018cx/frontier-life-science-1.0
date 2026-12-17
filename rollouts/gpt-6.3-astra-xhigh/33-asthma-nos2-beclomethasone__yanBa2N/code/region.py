from common import *
import struct, zlib, json


# Read the documented tabix linear index to get the enclosing BGZF byte range (1-based pos, 16 kb windows).
def blocks(path, chrom, start, end):
    with gzip.open(path, "rb") as f:
        assert f.read(4) == b"TBI\x01"
        nums = struct.unpack("<8i", f.read(32))
        ids = f.read(nums[-1]).decode().strip("\0").split("\0")
        for chromid in ids:
            nb = struct.unpack("<i", f.read(4))[0]
            for i in range(nb):
                b, c = struct.unpack("<Ii", f.read(8))
                f.read(16 * c)
            n = struct.unpack("<i", f.read(4))[0]
            offsets = np.frombuffer(f.read(8 * n), dtype="<u8").astype("int64")
            if chromid in [str(chrom), "chr" + str(chrom)]:
                a = offsets[: (start - 1) // 16384 + 1].max()
                b = offsets[(end - 1) // 16384 + 1 :]
                b = b[b > a][0]
                return int(a) >> 16, (int(b) >> 16) + 65535
    raise ValueError(ids)


urls = [
    "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_"
    + n
    + ".gz"
    for n in ["J10_ASTHMA_EXMORE", "ASTHMA_ALLERG", "ASTHMA_CHILD_EXMORE"]
] + [
    "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000271/QTD000271.all.tsv.gz"
]


def region(url, start=27528000, end=28028000, chrom="17"):
    name = url.split("/")[-1]
    qtl = "QTD" in name
    idx = raw / (name + ".tbi")
    f = raw / f"{name}.{chrom}_{start}_{end}.tsv.gz"
    if not idx.exists():
        idx.write_bytes(get(url + ".tbi").content)
    lo, hi = blocks(idx, chrom, start, end)
    print(name, lo, hi, "bytes", hi - lo + 1, flush=True)
    if not f.exists():
        r = get(url, headers={"Range": f"bytes={lo}-{hi}"}, stream=True)
        assert r.status_code == 206 and r.headers["Content-Range"].startswith(
            f"bytes {lo}-"
        )
        compressed = r.content
        lines = []
        while len(compressed) > 18:
            assert compressed[:3] == b"\x1f\x8b\x08"
            n = int.from_bytes(compressed[16:18], "little") + 1
            if n > len(compressed):
                break
            lines.append(zlib.decompress(compressed[:n], 31))
            compressed = compressed[n:]
        rows = b"".join(lines).split(b"\n")[1:-1]
        pos = [int(row.split(b"\t", 3)[2 if qtl else 1]) for row in rows]
        assert min(pos) < start and max(pos) > end
        print(
            name,
            "enclosing",
            min(pos),
            max(pos),
            "rows",
            len(rows),
            "example",
            rows[0][:220],
            flush=True,
        )
        with gzip.open(f, "wb") as fp:
            for i, p in enumerate(pos):
                if start <= p <= end:
                    fp.write(rows[i] + b"\n")
    return f


if __name__ == "__main__":
    with cf.ThreadPoolExecutor(3) as pool:
        list(pool.map(region, urls))
