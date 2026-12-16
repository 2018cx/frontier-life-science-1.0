"""GSE294021: bulk RNA-seq of human iPSC cardiomyocytes, HUVEC and iPSC
fibroblasts seeded on TTR fibrils (WT, V30M, V122I) versus negative control,
3 replicates each. Differential expression per cell type and treatment."""
import gzip
import re

import numpy as np
import pandas as pd
from scipy import special, stats

G = "/app/data/raw/geo/GSE294021"
cnt = pd.read_csv(f"{G}/GSE294021_Raw_counts.tsv.gz", sep="\t", index_col=0)
cnt.index = [re.sub(r"\.\d+$", "", i) for i in cnt.index]
cnt = cnt.groupby(level=0).sum()
# The 36 GEO samples are the columns without the "_1-2-3" suffix (see
# !Sample_description library names); suffixed columns are not GEO samples.
cnt = cnt[[c for c in cnt.columns if not c.endswith("_1-2-3")]]
assert cnt.shape[1] == 36, cnt.shape
meta = []
for t in cnt.columns:
    cell = "CM" if t.startswith("CM_") else ("EC" if t.startswith("Huvec") else "FB")
    trt = "V122I" if "V122I" in t else ("V30M" if "V30M" in t else ("WT" if "WT" in t else "neg"))
    meta.append((t, cell, trt, t.split("_")[1]))
meta = pd.DataFrame(meta, columns=["sample", "cell", "trt", "passage"])
meta.to_csv("/app/analysis/tables/GSE294021_sample_metadata.csv", index=False)
keep = (cnt > 0).sum(axis=1) >= 6
c = cnt[keep].astype(float)
lib = c.sum(axis=0)
lcpm = np.log2(c.div(lib, axis=1) * 1e6 + 0.5)
lcpm.to_csv("/app/analysis/tables/GSE294021_log2cpm.csv.gz", compression="gzip")

def de(cell, trt, alpha=0.05):
    a = meta[(meta.cell == cell) & (meta.trt == trt)]["sample"]
    b = meta[(meta.cell == cell) & (meta.trt == "neg")]["sample"]
    A, B = lcpm[a].values, lcpm[b].values
    lfc = A.mean(1) - B.mean(1)
    t, p = stats.ttest_ind(A, B, axis=1, equal_var=False)
    q = np.ones_like(p)
    ok = np.isfinite(p)
    o = np.argsort(p[ok]); n = ok.sum()
    qq = np.minimum.accumulate((p[ok][o] * n / np.arange(1, n + 1))[::-1])[::-1]
    q[np.where(ok)[0][o]] = np.minimum(qq, 1)
    d = pd.DataFrame({"gene": lcpm.index, "log2FC": lfc, "mean_ctrl": B.mean(1), "p": p, "q": q})
    d["expressed_ctrl"] = d.mean_ctrl > np.log2(5.5)  # ~ >5 CPM
    sig = d[(d.q < alpha) & (d.expressed_ctrl) & (d.log2FC.abs() > 1)]
    return d, sig

out = {}
for cell in ("CM", "EC", "FB"):
    for trt in ("WT", "V30M", "V122I"):
        d, sig = de(cell, trt)
        d.to_csv(f"/app/analysis/tables/GSE294021_DE_{cell}_{trt}_vs_neg.csv", index=False)
        out[(cell, trt)] = (len(sig), int((sig.log2FC > 0).sum()), int((sig.log2FC < 0).sum()))
        if trt == "V122I":
            top = d[d.expressed_ctrl].sort_values("p").head(25)
            print(f"\n{cell} {trt}: top genes")
            print(top[["gene", "log2FC", "mean_ctrl", "p", "q"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
res = pd.DataFrame([(c, t, *v) for (c, t), v in out.items()], columns=["cell", "treatment", "n_sig", "up", "down"])
print("\nDE genes (q<0.05, |log2FC|>1, expressed in control):")
print(res.to_string(index=False))
res.to_csv("/app/analysis/tables/GSE294021_DE_summary.csv", index=False)


def fit_f_prior(s2, df):
    """Method-of-moments fit of s0^2, d0 for a scaled-F prior on variances
    (Smyth 2004, as in limma): trigamma inversion on log variances."""
    s2 = s2[s2 > 0]
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    target = e.var() - special.polygamma(1, df / 2)  # = trigamma(d0/2)
    if target <= 0:
        d0 = np.inf
    else:
        from scipy.optimize import brentq
        d0 = 2 * brentq(lambda x: special.polygamma(1, x) - target, 1e-4, 1e4)
    d0 = float(np.clip(d0, 1.0, 50.0))
    s02 = float(np.exp(e.mean() - (special.digamma(d0 / 2) - np.log(d0 / 2))))
    return s02, d0


def paired_moderated(cell, trt, alpha=0.05):
    """Passage-paired comparison: each passage contributes one treated-minus-
    control log2CPM difference; limma-style moderated t across genes."""
    m = meta[meta.cell == cell]
    diffs = []
    for pg in sorted(m.passage.unique()):
        a = m[(m.passage == pg) & (m.trt == trt)]["sample"].iloc[0]
        b = m[(m.passage == pg) & (m.trt == "neg")]["sample"].iloc[0]
        diffs.append(lcpm[a] - lcpm[b])
    D = np.vstack([d.values for d in diffs])  # passages x genes
    n = D.shape[0]
    mean = D.mean(0)
    s2 = D.var(0, ddof=1) / n
    df = n - 1
    s02, d0 = fit_f_prior(s2[expressed.values], df)
    s2mod = (d0 * s02 + df * s2) / (d0 + df)
    t = mean / np.sqrt(s2mod)
    p = 2 * stats.t.sf(np.abs(t), df + d0)
    q = np.ones_like(p)
    ok = np.isfinite(p)
    o = np.argsort(p[ok]); k = ok.sum()
    q[np.where(ok)[0][o]] = np.minimum(np.minimum.accumulate((p[ok][o] * k / np.arange(1, k + 1))[::-1])[::-1], 1)
    d = pd.DataFrame({"gene": lcpm.index, "log2FC": mean, "t": t, "p": p, "q": q,
                      "expressed": expressed, "dir_passages": (D > 0).sum(0)})
    d.to_csv(f"/app/analysis/tables/GSE294021_pairedDE_{cell}_{trt}_vs_neg.csv", index=False)
    sig = d[d.expressed & (d.q < alpha)]
    return d, sig, d0


expressed = lcpm[meta[meta.trt == "neg"]["sample"]].mean(axis=1) > np.log2(5.5)
print("\nPassage-paired moderated t-test (limma-style); expressed genes:",
      int(expressed.sum()))
summ = []
for cell in ("CM", "EC", "FB"):
    for trt in ("WT", "V30M", "V122I"):
        d, sig, d0 = paired_moderated(cell, trt)
        summ.append((cell, trt, len(sig), int((sig.log2FC > 0).sum()), int((sig.log2FC < 0).sum()),
                     int((sig.log2FC.abs() > 1).sum()), round(d0, 1)))
        if trt == "WT":
            top = d[d.expressed].sort_values("p").head(30)
            print(f"\n{cell} {trt} vs neg: top 30")
            print(top[["gene", "log2FC", "t", "p", "q", "dir_passages"]].to_string(index=False, float_format=lambda x: f"{x:.3g}"))
summ = pd.DataFrame(summ, columns=["cell", "treatment", "n_q05", "up", "down", "n_absLFC_gt1_q05", "d0"])
print("\nPaired moderated DE (q<0.05):")
print(summ.to_string(index=False))
summ.to_csv("/app/analysis/tables/GSE294021_paired_DE_summary.csv", index=False)

# concordance of responses between fibril types within cell type
print("\nPearson r of log2FC across fibril types (expressed genes):")
for cell in ("CM", "EC", "FB"):
    ds = {t: de(cell, t)[0] for t in ("WT", "V30M", "V122I")}
    m = ds["WT"].expressed_ctrl.values
    print(cell, "WT~V30M %.3f  WT~V122I %.3f  V30M~V122I %.3f" % (
        np.corrcoef(ds["WT"].log2FC[m], ds["V30M"].log2FC[m])[0, 1],
        np.corrcoef(ds["WT"].log2FC[m], ds["V122I"].log2FC[m])[0, 1],
        np.corrcoef(ds["V30M"].log2FC[m], ds["V122I"].log2FC[m])[0, 1]))
ttr = "ENSG00000118271"
print("\nTTR raw counts per sample:")
print(cnt.loc[ttr].to_string() if ttr in cnt.index else "TTR not in count matrix")
print("\nlibrary sizes (kept genes):", lib.round(0).to_dict())
