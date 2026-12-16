"""Link 1, perturbation with controls: does TGF-beta1 (the canonical fibroblast-activation stimulus) change TNIK
in cultured lung fibroblasts? Two public raw-count RNA-seq series:
  GSE97829  MRC-5 lung fibroblasts, 10 ng/mL TGF-b1 24 h vs control, n=3/3
  GSE110021 WI-38 lung fibroblasts, TGF-b vs control, day 1 and day 20, n=3/3 each
Positive controls (known TGF-b-induced activation genes) and negative controls (housekeeping) are reported alongside TNIK.
Outputs: tables/tgfb_perturbation.json
"""
import json, sys
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, "/app/analysis")
from geo_tools import bh, ols_full

CTRL = {"up": ["SERPINE1", "COL1A1", "COL1A2", "COL3A1", "ACTA2", "POSTN", "FN1", "CCN2", "CTHRC1", "TAGLN", "TGFB1"],
        "flat": ["ACTB", "GAPDH", "TBP", "RPLP0", "B2M", "MAP4K4", "MINK1"]}
out = {}

def de(counts, groups, label, extra=None):
    counts = counts[counts.sum(1) >= 10]
    cpm = counts / counts.sum(0) * 1e6
    Y = np.log2(cpm + 1).T.values
    X = np.column_stack([np.ones(len(groups[0]))] + groups).astype(float)
    B, SE, t, p, df = ols_full(X, Y)
    r = pd.DataFrame({"coef_log2FC": B[1], "se": SE[1], "t": t[1], "p": p[1]}, index=counts.index)
    r["q"] = bh(r.p)
    r["rank"] = r.t.abs().rank(ascending=False).astype(int)
    rep = {}
    for k, genes in CTRL.items():
        for g in genes:
            if g in r.index:
                rep[g] = dict(log2FC=round(float(r.loc[g, "coef_log2FC"]), 3), q=float(r.loc[g, "q"]))
    print(f"== {label}: n genes {len(r)}, q<0.05: {(r.q<0.05).sum()}")
    print("   TNIK:", r.loc["TNIK"].round(4).to_dict() if "TNIK" in r.index else "absent")
    print("   controls:", {k: v["log2FC"] for k, v in rep.items()})
    out[label] = dict(n_genes=int(len(r)), TNIK=r.loc["TNIK"].round(5).to_dict() if "TNIK" in r.index else None, controls=rep,
                      corr_TNIK_vs_activation_score=None)
    return r, Y, X

# ---- GSE97829 ----
c = pd.read_csv("/app/data/raw/GSE97829_tablecounts.txt.gz", sep="\t", index_col=0)
g = (c.columns.str.startswith("TGF")).astype(int)
r, Y, X = de(c, [g], "GSE97829_MRC5_TGFb_24h")

# ---- GSE110021 ----
c2 = pd.read_csv("/app/data/raw/GSE110021_counts.Aug2015.txt.gz", sep="\t", index_col=0)
an = pd.read_csv("/app/data/raw/GSE110021_counts.voom.annot.txt.gz", sep="\t", usecols=["EntrezGene", "GeneSymbol"])
an["EntrezGene"] = an["EntrezGene"].astype(str)
sym = an.drop_duplicates("EntrezGene").set_index("EntrezGene")["GeneSymbol"]
c2.index = c2.index.astype(str)
c2 = c2.loc[c2.index.isin(sym.index)]
c2["__s"] = sym.reindex(c2.index).values
c2 = c2.groupby("__s").sum()          # sum counts of transcripts mapping to the same gene
print("GSE110021 gene-level matrix", c2.shape)
print(c2.columns.tolist())
timept = np.array([1 if s.startswith("D1") else 20 for s in c2.columns])
tgf = np.array([0 if ".noTGFb." in s else 1 for s in c2.columns])
# batch: each biological replicate has its own S number (S1..S3) -> paired by replicate
rep = np.array([int(s.split(".")[2].split("_")[0]) for s in c2.columns])
for tp in [1, 20]:
    m = timept == tp
    # paired analysis: difference within replicate
    rows = {}
    for rr in [1, 2, 3]:
        a = c2.columns[(m) & (tgf == 1) & (rep == rr)]; b = c2.columns[(m) & (tgf == 0) & (rep == rr)]
        # match by replicate only (a: D1.TGFb.1_S1_*), b: D1.noTGFb.1_S1_*
        rows[rr] = (c2[b].mean(1), c2[a].mean(1))
    keep = c2.sum(1) >= 20
    d = pd.DataFrame({rr: np.log2((rows[rr][1][keep] / rows[rr][1][keep].sum() * 1e6) + 1) -
                         np.log2((rows[rr][0][keep] / rows[rr][0][keep].sum() * 1e6) + 1) for rr in rows})
    mean_d = d.mean(1); sd = d.std(1, ddof=1)
    tstat = mean_d / (sd / np.sqrt(3)); p = 2 * stats.t.sf(np.abs(tstat), 2)
    res = pd.DataFrame({"log2FC": mean_d, "t": tstat, "p": p}); res["q"] = bh(res.p)
    res["rank"] = res.t.abs().rank(ascending=False)
    print(f"== GSE110021 WI38 day{tp} paired TGFb vs control: n genes {len(res)}, q<0.05: {(res.q<0.05).sum()}")
    print("   TNIK:", res.loc["TNIK"].round(4).to_dict() if "TNIK" in res.index else "absent")
    repc = {k: {g: round(float(res.loc[g, "log2FC"]), 3) for g in v if g in res.index} for k, v in CTRL.items()}
    print("   controls:", repc)
    out[f"GSE110021_WI38_day{tp}_paired"] = dict(n_genes=int(len(res)), TNIK=res.loc["TNIK"].round(5).to_dict() if "TNIK" in res.index else None, controls=repc)
json.dump(out, open("/app/analysis/tables/tgfb_perturbation.json", "w"), indent=1, default=float)
