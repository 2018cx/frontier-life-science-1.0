from tissue import *
import json, glob, sys
from scipy.io import mmread
from scipy.sparse import coo_matrix
from scipy.stats import mannwhitneyu

mx = pd.read_table(T / "heart116.tsv", index_col=0)
meta = pd.read_table(
    raw / "sra.sra.SRP151309.MD.gz",
    usecols=["rail_id", "external_id", "experiment_title"],
)
meta["id"] = meta.experiment_title.str.split(": ").str[-1].str.split(";").str[0]
assert set(mx.index) == set(meta.id)
names = meta.set_index("external_id").id.to_dict()
rails = meta.set_index("rail_id").id.to_dict()


def canon(k):
    gene = json.load(open(raw / ("s" + str(k) + "gene.json")))
    t = next(t for t in gene["Transcript"] if t["is_canonical"])
    return [
        ("chr" + gene["seq_region_name"], e["end"] + 1, q["start"] - 1, "+")
        for e, q in zip(t["Exon"], t["Exon"][1:])
    ]


for f in raw.glob("junction_*json"):
    d = {v["junctionId"]: v["median"] for v in json.load(open(f))["data"]}
    z = [d.get(f"{c}:{s}-{e}:{r}", np.nan) for c, s, e, r in canon(2)]
    print(f.name, "GTEx medians", z, "supported", sum(x > 0 for x in z))
if "exons" in sys.argv:
    f = gzip.open(raw / "sra.exon_sums.SRP151309.G029.gz", "rt")
    h = [next(f) for _ in range(3)][-1]
    sub = [l for l in f if l.startswith("chr16|3148") or l.startswith("chr16|31490")]
    a = pd.read_table(io.StringIO(h + "".join(sub)), index_col=0)
    a = a.rename(columns=names)
    assert set(a.columns) == set(mx.index)
    print("recount3 exons chr16")
    r = []
    for s, v in a.iterrows():
        c, x, y, d = s.split("|")
        x = int(x)
        y = int(y)
        if x < 31483002 or y > 31490860 or d != "+":
            continue
        r.append([x, y, int(v.sum()), int((v > 0).sum()), int(v.median())])
    r = pd.DataFrame(
        r, columns=["start", "end", "base_sum", "samples", "median"]
    ).drop_duplicates()
    key = [
        (e["start"], e["end"])
        for t in json.load(open(raw / "s2gene.json"))["Transcript"]
        if t["is_canonical"]
        for e in t["Exon"]
    ]
    r["exon"] = [key.index(k) + 1 if k in key else 0 for k in zip(r.start, r.end)]
    r = r[r.exon > 0]
    assert r.exon.is_unique
    print("exactly matched, deduplicated canonical intervals only")
    print(r.to_string(index=False))
    print(
        "fraction of matched summed base coverage from last two exons",
        r.loc[r.exon >= 13, "base_sum"].sum() / r.base_sum.sum(),
    )
    r.to_csv(T / "exons.tsv", sep="\t", index=False)
if "junctions" in sys.argv:
    stem = "sra.junctions.SRP151309.ALL."
    a = pd.read_table(
        raw / (stem + "RR.gz"), usecols=["chromosome", "start", "end", "strand"]
    )
    idx = pd.read_table(raw / (stem + "ID.gz")).rail_id.map(rails)
    assert set(idx) == set(mx.index)
    m = mmread(raw / (stem + "MM.gz")).tocsr()
    assert m.shape == (len(a), len(idx))
    a = a.reset_index().set_index(["chromosome", "start", "end", "strand"])["index"]
    print("matrix", m.shape, m.nnz)
    for k in [2, 1]:
        d = canon(k)
        tot = {
            str(i): m[a[i], :].toarray().ravel() if i in a else np.zeros(len(idx))
            for i in d
        }
        b = pd.DataFrame(tot, index=idx)
        t = b.sum(1)
        print(
            "SLC5A" + str(k),
            "junction totals",
            b.sum(0).astype(int).to_list(),
            "nonzero",
            sum(b.sum(0) > 0),
            "n_any/n_all",
            sum(t > 0),
            sum(b.min(1) > 0),
            "total/median/max",
            t.sum(),
            t.median(),
            t.max(),
        )
        b.to_csv(T / f"junctions{k}.tsv", sep="\t")
        q = mx.copy()
        q["support"] = t
        q["failing"] = q.label != "non-failing"
        q["any"] = q.support > 0
        print(
            q.groupby("failing").support.agg(["size", "sum", "mean", "median", "max"])
        )
        v = pd.crosstab(q.failing, q["any"])
        print(v, st.fisher_exact(v) if v.shape == (2, 2) else "")
        print("RPKM correlation", st.spearmanr(q.support, q["SLC5A" + str(k)]))
