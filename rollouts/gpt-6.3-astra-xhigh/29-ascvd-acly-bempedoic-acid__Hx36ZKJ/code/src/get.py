from pathlib import Path
import requests, concurrent.futures as cf, gzip, json, struct, io, os, time, zlib

R = Path("raw")
O = Path("results")


def jobs(f, args, n=5):
    with cf.ThreadPoolExecutor(n) as pool:
        fs = [pool.submit(f, x) for x in args]
        for x, t in zip(args, fs):
            if t.exception():
                print("ERROR", x, repr(t.exception()), flush=True)


def get(url, path=None, interval=None):
    if path and path.exists():
        return path.read_bytes()
    for i in range(5):
        try:
            h = {"Range": "bytes=%d-%d" % interval} if interval else {}
            with requests.get(url, headers=h, timeout=(12, 65), stream=True) as a:
                a.raise_for_status()
                if interval:
                    assert a.status_code == 206 and a.headers[
                        "Content-Range"
                    ].startswith("bytes %s-" % interval[0]), (a.status_code, a.headers)
                b = a.content
            if path:
                path.write_bytes(b)
            return b
        except Exception:
            if i == 4:
                raise
            time.sleep(i + 1)


def tbi(url, tag, chrom, start, end):
    data = io.BytesIO(gzip.decompress(get(url + ".tbi", R / (tag + ".tbi"))))
    assert data.read(4) == b"TBI\x01"

    def num():
        return struct.unpack("<i", data.read(4))[0]

    n = num()
    data.read(24)
    names = data.read(num()).rstrip(b"\0").decode().split("\0")
    idx = names.index(str(chrom) if str(chrom) in names else "chr" + str(chrom))
    for j in range(idx + 1):
        for _ in range(num()):
            data.read(4)
            data.seek(num() * 16, 1)
        a = num()
        pos = struct.unpack("<%dQ" % a, data.read(8 * a))
    l = next(i >> 16 for i in reversed(pos[: (start >> 14) + 1]) if i)
    r = next(i >> 16 for i in pos[(end >> 14) + 2 :] if i >> 16 > l) + 131072

    def inflate(b):
        obj = zlib.decompressobj(31)
        out = []
        while b:
            out.append(obj.decompress(b))
            b = obj.unused_data
            obj = zlib.decompressobj(31)
        return b"".join(out)

    header = inflate(get(url, R / (tag + ".head.bin"), (0, 65535))).split(b"\n")
    (R / (tag + ".header")).write_bytes(b"\n".join(header[: min(500, len(header) - 1)]))
    raw = inflate(get(url, None, (l, r))).split(b"\n")[1:-1]
    print(tag, chrom, len(raw), raw[0][:180], raw[-1][:90], flush=True)
    return raw


if __name__ == "__main__":
    base = "https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/ancestry_specific/"
    urls = {
        "ldl": base + "LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz",
        "cad": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90132001-GCST90133000/GCST90132314/harmonised/GCST90132314.h.tsv.gz",
        "kg": "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr17.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
        "nf": base
        + "nonFinnish_only_LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz",
        "fin": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_I9_CORATHER.gz",
    }

    def extract(t):
        file = R / (t + ".txt.gz")
        c = 41898000 if t in ["cad", "fin"] else 40055000
        if not file.exists():
            file.write_bytes(
                gzip.compress(
                    b"\n".join(tbi(urls[t], t, 17, c - 650000, c + 650000)) + b"\n"
                )
            )

    (R / "gwas_urls.json").write_text(json.dumps(urls, indent=2))
    jobs(extract, urls)
