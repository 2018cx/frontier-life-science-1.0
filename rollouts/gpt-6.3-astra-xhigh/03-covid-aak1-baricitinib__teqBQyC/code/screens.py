"""Retrospective contrasts for AAK1 and the prespecified screen control ACE2 only."""

import numpy as np, pandas as pd, tarfile, gzip, os, re
from pathlib import Path
from scipy.stats import rankdata
from statsmodels.stats.multitest import multipletests

os.chdir(Path(__file__).resolve().parent)
raw = Path("raw")
out = Path("tables")
res = []
guides = []
rpts = []
dist = {}
contrasts = []
rng = np.random.default_rng(73819)


def read(n):
    return pd.read_csv(next(raw.glob("GSE" + n + "*.gz")), sep="\t", low_memory=False)


def in_tar(n):
    frames = []
    with tarfile.open(raw / f"GSE{n}_RAW.tar") as t:
        for m in t:
            with gzip.open(t.extractfile(m)) as z:
                if n == "158298":
                    d = pd.read_csv(
                        z, sep="\t", names=["sgRNA", m.name.split("_")[1].split(".")[0]]
                    )
                    d["Gene"] = d.sgRNA.str.split("_", n=2).str[-1]
                else:
                    d = pd.read_csv(z, sep="\t", keep_default_na=False).query(
                        "Gene not in ['', '0']"
                    )
            frames.append(d.set_index(["sgRNA", "Gene"]))
    return pd.concat(frames, axis=1).fillna(0).reset_index()


def ctrl(g):
    return g.str.match(
        r"(?i)^(non[-_ ]?target|negative_control|lacZ$|luciferase$|EGFP$)"
    ).to_numpy()


def test(name, d, sel, ref, base=None, kind="KO", against=None):
    # indices refer to original sample columns. Normalizing to null guides cancels library offsets.
    g = d.Gene.astype(str)
    neg = ctrl(g)
    assert neg.sum() >= 100
    n = len(d)
    sam = d.columns
    q = lambda jj: d.iloc[:, jj].fillna(0).to_numpy(float)
    x, y = q(sel), q(ref)
    b = q(base) if base is not None else y
    contrasts.append(
        [
            name,
            ";".join(sam[sel]),
            ";".join(sam[ref]),
            ";".join(sam[base]) if base is not None else "as_ref",
            str(against),
        ]
    )

    def scores(pc):
        s = np.log2(x + pc) - np.log2(y + pc).mean(1)[:, None]
        sc = s.mean(1)
        if against:
            sc -= np.log2(q(against[0]) + pc).mean(1) - np.log2(
                q(against[1]) + pc
            ).mean(1)
            s = sc[:, None]
        return sc - np.median(sc[neg]), s - np.median(s[neg], axis=0)

    score, sr = scores(1)
    sens, _ = scores(5)
    valid = b.mean(1) >= 10
    # contrast-blind input where available, else reference
    valid &= np.isfinite(score)
    for gene in ["AAK1", "ACE2"]:
        isgene = (g == gene).to_numpy()
        keep = isgene & valid
        k = int(keep.sum())
        all_eff = score[isgene]
        for j, idx in enumerate(np.flatnonzero(isgene)):
            guides.append(
                [
                    name,
                    gene,
                    j + 1,
                    idx + 1,
                    valid[idx],
                    ",".join(map(str, b[idx])),
                    ",".join(map(str, y[idx])),
                    ",".join(map(str, x[idx])),
                    score[idx],
                    sens[idx],
                ]
            )
        if not k:
            continue
        eff = np.median(score[keep])
        refpool = score[neg & valid]
        a = score[keep]
        reps = np.median(sr[keep, :], axis=0)

        # sample distinct guides within each null set; control-centered directional empirical tail
        def null(pos):
            v = score[pos]
            ix = rng.integers(len(v), size=(40000, k))
            ix = ix[(np.diff(np.sort(ix, axis=1), axis=1) != 0).all(1)]
            return np.median(v[ix], axis=1)

        z = null(neg & valid)
        tail = lambda v, e: (1 + np.sum(v >= e)) / (len(v) + 1)
        # sensitivity: random sets drawn from the 1000 background guides nearest each reference abundance
        bg = np.flatnonzero(valid & ~neg & ~isgene)
        ab = np.log2(1 + b.mean(1))
        match = np.array(
            [
                bg[np.argpartition(abs(ab[bg] - ab[i]), 999)[:1000]]
                for i in np.flatnonzero(keep)
            ]
        )
        mid = match[np.arange(k), rng.integers(1000, size=(30000, k))]
        mid = mid[(np.diff(np.sort(mid, axis=1), axis=1) != 0).all(1)]
        mz = np.median(score[mid], axis=1)
        # gene-level genome reference, retaining actual guide grouping
        t = (
            pd.DataFrame({"g": g, "s": score})[valid & ~neg]
            .groupby("g")
            .s.agg(["size", "median"])
        )
        t = t[t["size"] >= 2]["median"]
        if gene == "AAK1":
            dist[name] = t
        lo = (
            np.min([np.median(np.delete(a, i)) for i in range(k)]) if k >= 2 else np.nan
        )
        hi = (
            np.max([np.median(np.delete(a, i)) for i in range(k)]) if k >= 2 else np.nan
        )
        res.append(
            dict(
                name=name,
                kind=kind,
                gene=gene,
                n=k,
                total=isgene.sum(),
                pos=(a > 0).sum(),
                effect=eff,
                all=np.median(all_eff),
                pc5=np.median(sens[keep]),
                loo_min=lo,
                loo_max=hi,
                p_ctrl=tail(z, eff),
                p_match=tail(mz, eff),
                p_genes=tail(t.values, eff),
                lower_ctrl=tail(-z, -eff),
                lower_match=tail(-mz, -eff),
                lower_genes=tail(-t.values, -eff),
                n_ctrl=len(refpool),
                null025=np.quantile(z, 0.025),
                null975=np.quantile(z, 0.975),
                detected=(x[neg].sum(1) > 0).mean(),
                rep_effects=";".join("%.2f" % m for m in reps),
            )
        )


a = read("178699").rename(columns={"GENE": "Gene"})
for c, i, j, b in [
    ("Calu3", 21, 18, 17),
    ("Huh7", 14, 11, 10),
    ("Caco2", 25, 28, 24),
    ("HEK", 32, 35, 31),
]:
    test("178699_" + c, a, list(range(i, i + 3)), list(range(j, j + 3)), [b])
a = read("162038")
test("162038_Huh75", a, [11, 12, 13], [18, 19, 20], [17])
test("162038_other", a, [10], [18, 19, 20], [17], "secondary")
a = read("177543")
test("177543_HEK", a, [11, 12, 13], [5, 6, 7], [2, 3, 4])
test("177543_late", a, [14, 15, 16], [8, 9, 10], [2, 3, 4], "secondary")
a = read("197962")
test("197962_Calu3", a, [2, 3, 4, 5, 6], [7, 8], [9, 10])
for lab, cols in [("WT", [2]), ("Alpha", [3, 4]), ("Beta", [5, 6])]:
    test("197962_" + lab, a, cols, [7, 8], [9, 10], "secondary")
test("335103_H23", read("335103_H23"), [8, 9, 10], [5, 6, 7], [2, 3, 4])
test("335103_HEK", read("335103_HEK"), [4], [3], [2])
test("237122_IGROV1", read("237122"), [4], [2], None, "pre")
test("177537_HEK", read("177537"), [6, 7, 8, 9], [2, 3, 4, 5], None, "pre")
test("158298_A549", in_tar("158298"), [4, 5], [3], None, "pre")
for c, x, y, b in [
    ("Calu3", [6, 7], [3, 4], [2]),
    ("A549", [4], [3], [2]),
    ("Huh7", [5, 6, 7, 8], [3, 4], [2]),
]:
    p = next(raw.glob(f"GSE175666_{c}_*.xlsx"))
    pf = Path(str(p) + ".counts.tsv.gz")
    if not pf.exists():
        pd.read_excel(p, sheet_name=1).to_csv(pf, index=False, sep="\t")
    d = pd.read_csv(pf, sep="\t", low_memory=False).rename(
        columns={"Gene Symbol": "Gene"}
    )
    test("175666_" + c, d, x, y, b, "pre")
    if c == "Calu3":
        test("175666_Calu3late", d, [8], [5], b, "secondary")
a = in_tar("240991")
test("240991_CRISPRa", a, [2, 3], [4, 5], None, "activation")
a = pd.read_csv(raw / "GSE206996_Count.files.txt.gz", sep="\t", skiprows=2)
d = a.iloc[:, :6].merge(
    a.iloc[:, 7:13], left_on="sgRNA", right_on="sgRNA.1", validate="1:1"
)
assert (d.Gene == d["Gene.1"]).all()
test("206996_Spike", d, [4], [5], [2], "reporter")
test("206996_VSVG", d, [10], [11], [8], "reporter")
test("206996_delta", d, [4], [5], [2, 8], "reporter", ([10], [11]))
tab = pd.DataFrame(res)
tab["directional_ctrl"] = np.where(tab.kind == "activation", tab.lower_ctrl, tab.p_ctrl)
tab["directional_match"] = np.where(
    tab.kind == "activation", tab.lower_match, tab.p_match
)
tab["holm"] = tab.groupby("gene").directional_ctrl.transform(
    lambda s: multipletests(s, method="holm")[1]
)
tab["holm_matched"] = tab.groupby("gene").directional_match.transform(
    lambda s: multipletests(s, method="holm")[1]
)
tab.to_csv(out / "screens.tsv", sep="\t", index=False)
pd.DataFrame(
    guides,
    columns="name gene guide_no row_in_matrix pass_filter baseline reference selected log2 log2pc5".split(),
).to_csv(out / "guides.tsv", sep="\t", index=False)
pd.DataFrame(
    contrasts, columns="name selected reference baseline subtract".split()
).to_csv(out / "contrasts.tsv", sep="\t", index=False)
s = tab.loc[tab.gene == "AAK1"].set_index("name").copy()
s["ACE2"] = tab[tab.gene == "ACE2"].set_index("name").effect
print(
    s[
        [
            "kind",
            "n",
            "pos",
            "effect",
            "pc5",
            "p_ctrl",
            "p_match",
            "p_genes",
            "holm",
            "detected",
            "ACE2",
            "rep_effects",
        ]
    ]
    .round(4)
    .to_string()
)
# Preserve within-gene correlation when assessing replication. Equal weight per series.
for group in [
    "all controlled KO",
    "at least three retained AAK1 guides",
    "omit 197962",
]:
    pick = s.index[
        (s.kind == "KO")
        & ((s.n >= 3) if group != "all controlled KO" else (s.n > 0))
        & (~s.index.str.startswith("197962") if group == "omit 197962" else (s.n > 0))
    ]
    mat = pd.DataFrame({c: dist[c].rank(pct=True) for c in pick}).dropna()
    bystudy = mat.T.groupby(lambda c: c[:6]).mean().T
    mean = bystudy.mean(axis=1)
    for gene in ["AAK1", "ACE2"]:
        if gene in mean:
            print(
                group,
                len(pick),
                "models",
                bystudy.shape[1],
                "series",
                len(mean),
                "complete genes",
                gene,
                "mean percentile",
                mean[gene],
                "upper tail",
                sum(mean >= mean[gene]) / len(mean),
                "by series",
                bystudy.loc[gene].round(3).to_dict(),
            )
print(
    tab[(tab.gene == "AAK1") & tab.kind.isin(["activation", "reporter"])][
        ["name", "lower_ctrl", "lower_match", "lower_genes", "holm_matched"]
    ]
    .round(5)
    .to_string(index=False)
)
print("matched tests", len(s), "min adj", s.holm_matched.min())
