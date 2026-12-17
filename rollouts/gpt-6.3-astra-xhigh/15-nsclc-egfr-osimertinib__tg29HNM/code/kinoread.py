from fetch import *
import zipfile, io, zlib, struct

bases = [
    "https://ftp.ebi.ac.uk/pride-archive/",
    "https://ftp.pride.ebi.ac.uk/pride/data/archive/",
]


def fetch(name):
    def piece(lo, hi):
        for j in range(10):
            try:
                url = bases[j % 2] + "2017/12/PXD005336/" + name
                r = requests.get(
                    url, headers={"Range": f"bytes={lo}-{hi-1}"}, timeout=18
                )
                assert r.status_code == 206 and len(r.content) == hi - lo
                return r.content
            except Exception as e:
                pass
        raise IOError((name, lo, hi))

    n = 445511504 if "BT474" in name else 374454257
    z = zipfile.ZipFile(io.BytesIO(piece(n - 50000, n)))
    print(
        name,
        [
            (v.filename, v.compress_size)
            for v in z.infolist()
            if v.filename.endswith(
                (
                    "summary.txt",
                    "proteinGroups.txt",
                    "peptides.txt",
                    "experimentalDesignTemplate.txt",
                )
            )
        ],
        flush=True,
    )
    for inf in z.infolist():
        if not inf.filename.endswith(
            (
                "summary.txt",
                "proteinGroups.txt",
                "experimentalDesignTemplate.txt",
                "peptides.txt",
            )
        ):
            continue
        out = raw / (name[:-4] + "_" + inf.filename.split("/")[-1])
        if out.exists():
            continue
        start = inf.header_offset + n - 50000
        end = min(n, start + inf.compress_size + 400)
        step = 400000
        with cf.ThreadPoolExecutor(4) as p:
            blob = b"".join(
                p.map(lambda i: piece(i, min(i + step, end)), range(start, end, step))
            )
        assert blob[:4] == b"PK\x03\x04"
        i = 30 + sum(struct.unpack("<HH", blob[26:30]))
        content = zlib.decompress(blob[i : i + inf.compress_size], -15)
        assert zlib.crc32(content) == inf.CRC
        out.write_bytes(content)
        print(out, len(content), flush=True)


with cf.ThreadPoolExecutor(2) as p:
    list(p.map(fetch, ["Osimertinib_txt.zip", "Osimertinib_inBT474_txt.zip"]))
