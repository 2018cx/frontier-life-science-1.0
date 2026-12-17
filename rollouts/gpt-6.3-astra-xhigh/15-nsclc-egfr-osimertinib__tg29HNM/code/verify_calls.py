from common import *
from Bio.Seq import Seq

cds = (raw / "cds.txt").read_text().strip()
ref = "".join((raw / "P00533.fasta").read_text().splitlines()[1:])
assert str(Seq(cds).translate()) == ref + "*"
print("CDS translates exactly to P00533", len(ref), "residues")
for first, last, alt in [
    (2235, 2249, ""),
    (2236, 2250, ""),
    (2239, 2247, ""),
    (2248, 2248, "C"),
    (2369, 2369, "T"),
    (2573, 2573, "G"),
]:
    seq = cds[: first - 1] + alt + cds[last:]
    aa = str(Seq(seq).translate())[:-1]
    if len(aa) < len(ref):
        hits = [
            (i + 1, ref[i : i + len(ref) - len(aa)])
            for i in range(len(aa))
            if ref[:i] + ref[i + len(ref) - len(aa) :] == aa
        ]
        print(first, last, cds[first - 1 : last], "deleted", hits)
    else:
        print(
            first,
            cds[first - 1 : last],
            alt,
            [f"{a}{j}{b}" for j, (a, b) in enumerate(zip(ref, aa), 1) if a != b],
        )
for lib in ["Avana", "KY"]:
    g = pd.read_csv(raw / (lib + "GuideMap.csv"))
    p = (
        g.loc[(g.Gene == "EGFR (1956)") & g.UsedByChronos, "GenomeAlignment"]
        .str.split("_")
        .str[1]
        .astype(int)
    )
    print(
        lib,
        p.tolist(),
        "nearest to any carrier EGFR call, bp",
        min(
            abs(i - j)
            for i in p
            for j in e[e.ModelID.isin(m[m.mut & m.primary].index)].Pos
        ),
    )
