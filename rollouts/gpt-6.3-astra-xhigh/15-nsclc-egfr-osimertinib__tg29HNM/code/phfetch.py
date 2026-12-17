from fetch import *

bases = [
    "https://ftp.ebi.ac.uk/pride-archive/",
    "https://ftp.pride.ebi.ac.uk/pride/data/archive/",
]


def get(name):
    out = raw / name
    if out.exists():
        return

    def piece(lo, hi):
        for i in range(24):
            try:
                r = requests.get(
                    bases[i % 2] + "2021/03/PXD020108/" + name,
                    headers={"Range": f"bytes={lo}-{hi-1}"},
                    timeout=12,
                )
                assert r.status_code == 206 and len(r.content) <= hi - lo
                return r.content, int(r.headers["Content-Range"].split("/")[-1])
            except Exception as e:
                pass
        raise ValueError((name, lo, hi))

    a, n = piece(0, 200000)
    print(name, n, flush=True)
    if n > 100_000_000:
        return
    with cf.ThreadPoolExecutor(3) as p:
        blob = a + b"".join(
            p.map(lambda j: piece(j, min(n, j + 220000))[0], range(200000, n, 220000))
        )
    assert len(blob) == n
    out.write_bytes(blob)
    print(name, "complete", len(blob), flush=True)


with cf.ThreadPoolExecutor(3) as p:
    list(
        p.map(
            get,
            [
                f"H1975_AZR3_AZR4_{a}_{b}.txt"
                for b in ["PhosphoSTYSites", "experimentalDesignTemplate"]
                for a in ["pY_DMSO", "pY_osi"]
            ]
            + [
                f"H1975_AZR3_AZR4_{a}_{b}.txt"
                for b in ["proteinGroups", "experimentalDesignTemplate"]
                for a in ["proteins_DMSO", "protein_osi"]
            ],
        )
    )
