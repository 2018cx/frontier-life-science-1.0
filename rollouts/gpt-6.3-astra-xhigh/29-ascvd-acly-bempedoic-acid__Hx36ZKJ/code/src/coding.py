from harmonize import *
from Bio.Seq import Seq
from Bio import SeqIO
import gemmi

cds = [a for a in json.load(open(R / "cds.json")) if a["Parent"] == "ENST00000352035"]
seq = Seq((R / "acly.cds").read_text().strip())
protein = SeqIO.read(R / "acly.fa", "fasta").seq
ps = [
    p
    for a in sorted(cds, key=lambda a: -a["start"])
    for p in range(a["end"], a["start"] - 1, -1)
]
print("CDS", len(ps), len(seq), len(protein), seq.translate()[:-1] == protein)
assert seq.translate()[:-1] == protein
x = load("ldl")
x = x[x.POS_b37.between(40023161, 40086795)].copy()
x["pos"] = x.POS_b37.map(lambda p: lift(17, p))
x = x[x.pos.isin(ps) & (x.REF.str.len() == 1) & (x.ALT.str.len() == 1)].copy()
g = pd.read_table(O / "ACLY.tsv")
ld = pd.read_table(O / "LDdosage.tsv.gz")
rows = []
for r in x.itertuples():
    i = ps.index(r.pos)
    a = str(Seq(r.REF).complement())
    b = str(Seq(r.ALT).complement())
    if b == seq[i]:
        b, a = a, b
    assert a == seq[i]
    j = i // 3
    ref = seq[3 * j : 3 * j + 3]
    alt = ref[: i % 3] + b + ref[i % 3 + 1 :]
    cons = str(ref.translate()) + str(j + 1) + str(alt.translate())
    rows.append(
        [
            r.rsID,
            r.pos,
            r.ALT,
            r.POOLED_ALT_AF,
            r.N,
            r.EFFECT_SIZE,
            r.SE,
            r.pvalue,
            str(ref),
            str(alt),
            cons,
            r.rsID in g.rs.values,
        ]
    )
a = pd.DataFrame(
    rows,
    columns="rs pos GLGC_EA AF N beta SE P codon alt_codon protein commonQC".split(),
)
print(a.sort_values("P").to_string(index=False))
a.to_csv(O / "coding.tsv", sep="\t", index=False)
for rs in a.query("commonQC").rs:
    if rs in ld:
        print(rs, "LD r2 with gene lead", ld[rs].corr(ld.rs12952040) ** 2)
