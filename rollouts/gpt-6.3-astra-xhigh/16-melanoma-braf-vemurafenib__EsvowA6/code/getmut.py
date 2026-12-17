from intervals import *
import csv, io, pandas as pd

name = "OmicsSomaticMutations.csv"


def getwin(x):
    g, lo, hi, c, a, b = x
    target = (c, (a + b) // 2)

    def key(line):
        chr, pos, *_ = line.split(b",")
        return chr.decode(), int(pos)

    while hi - lo > 220000:
        j = (hi + lo) // 2
        first = chunk(name, j, 6000).splitlines()[1]
        if key(first) > target:
            hi = j
        else:
            lo = j
    st = lo - 120000
    buf = chunk(name, st, hi - lo + 260000).splitlines()[1:-1]
    print(g, st, key(buf[0]), key(buf[-1]), len(buf), flush=True)
    assert key(buf[0]) < (c, a) and key(buf[-1]) > (c, b)
    return [r for r in buf if (c, a) <= key(r) <= (c, b)]


if __name__ == "__main__":
    wins = [
        ("BRAF", 128000000, 144000000, "chr7", 140680000, 140940000),
        ("BRAF", 304000000, 320000000, "chr7", 140680000, 140940000),
        ("NRAS", 1000000, 15000000, "chr1", 114680000, 114730000),
        ("NRAS", 160000000, 175000000, "chr1", 114680000, 114730000),
    ]
    rs = parallel(getwin, wins)
    header = chunk(name, 0, 20000).splitlines()[0]
    d = pd.read_csv(
        io.BytesIO(b"\n".join([header] + sum(rs, []))),
        usecols="ModelID Chrom Pos Ref Alt DP AF RefCount AltCount ProteinChange HugoSymbol VariantInfo VepImpact".split(),
    )
    d = d[d.HugoSymbol.isin(["BRAF", "NRAS"])]
    d.to_csv(A / "tables/mutcalls.csv", index=False)
    print(d.groupby(["HugoSymbol", "ProteinChange"]).size().nlargest(18))
    print(
        d[d.ProteinChange.str.contains("600", na=False)].head().to_string(index=False)
    )
