"""Differential expression for two public perturbation datasets.

GSE307420: human LX-2 hepatic stellate cells, 30 uM EVT0185 (ACLY/ACSS2
inhibitor) vs DMSO, in vector-control (PRP-empty) and SLC27A2-overexpressing
(PRP-SLC27A2) lines, all on a TGF-beta1 background.
GSE247358: mouse liver, hepatocyte-specific Acly/Acss2 double knockout (DKO)
vs wild-type.
"""
import gzip
import json

import numpy as np
import pandas as pd
from scipy import stats

CHOL = ["HMGCR", "HMGCS1", "INSIG1", "LDLR", "PCSK9", "SREBF2", "SQLE", "FDFT1", "MVD", "MVK",
        "IDI1", "CYP51A1", "DHCR7", "SC5D", "LSS", "HSD17B7", "DHCR24", "FDPS", "GGPS1", "NSDHL",
        "EBP", "TM7SF2", "MSMO1", "ACAT2", "ACAT1"]
LIPO = ["ACACA", "ACACB", "FASN", "SCD", "SCD5", "ACSS2", "ACLY", "SREBF1", "ELOVL6", "DGAT2",
        "PNPLA3", "PLIN2", "ACSL4", "ACSL1"]
HSC = ["ACTA2", "COL1A1", "COL3A1", "TIMP1", "FN1", "TGFB1", "CTGF", "PDGFRB", "LOX", "TAGLN"]
PANEL = CHOL + LIPO + HSC + ["SLC27A2", "SLC27A1", "SLC27A4", "SLC27A5"]


def gene_info(path, tax):
    rows = {}
    with gzip.open(path, "rt") as fh:
        fh.readline()
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > 2:
                rows[f[1]] = f[2]  # GeneID -> Symbol (col0 is tax_id)
    return rows


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        idx = order[i]
        val = p[idx] * n / (i + 1)
        prev = min(prev, val)
        q[idx] = prev
    return np.clip(q, 0, 1)


def de(mat, g1, g2, min_expr=1.0):
    """Welch t-test on log2 expression; mat rows=genes, cols=samples."""
    a = mat[g1].values
    b = mat[g2].values
    keep = (np.maximum(a.mean(1), b.mean(1)) >= min_expr)
    t, p = stats.ttest_ind(a, b, axis=1, equal_var=False)
    lfc = a.mean(1) - b.mean(1)
    out = pd.DataFrame({"gene": mat.index, "lfc": lfc, "t": t, "p": p, "keep": keep})
    out.loc[out.keep, "q"] = bh(out.loc[out.keep, "p"])
    out["q"] = out["q"].fillna(1.0)
    return out


# ---------------- GSE307420 (human) ----------------
ent2sym = gene_info("/app/analysis/data/human_gene_info.gz", 9606)
cnt = pd.read_csv("/app/analysis/data/GSE307420_counts.txt.gz", sep="\t")
cnt["Entrezid"] = cnt["Entrezid"].astype(str)
cnt = cnt.set_index("Entrezid")
cnt = cnt[~cnt.index.duplicated()]
lib = cnt.sum(0)
cpm = cnt.div(lib, axis=1) * 1e6
logcpm = np.log2(cpm + 1.0)
logcpm.index = [ent2sym.get(i, i) for i in logcpm.index]
logcpm = logcpm[~logcpm.index.duplicated()]
print("GSE307420: %d genes x %d samples; library sizes %.1f-%.1f M" %
      (logcpm.shape[0], logcpm.shape[1], lib.min() / 1e6, lib.max() / 1e6))
cols = list(logcpm.columns)
grp = {}
for c in cols:
    parts = c.split(".")
    grp.setdefault(".".join(parts[:-1]), []).append(c)
print("groups:", {k: len(v) for k, v in grp.items()})

results = {}
for name, (g1, g2) in {
    "EVT0185_vs_DMSO_empty": ("Empty.EVT0185", "Empty.DMSO"),
    "EVT0185_vs_DMSO_SLC27A2": ("A2.EVT0185", "A2.DMSO"),
    "SLC27A2_vs_empty_DMSO": ("A2.DMSO", "Empty.DMSO"),
    "TGFb1_vs_noTGFb1_empty": ("Empty.DMSO", "Empty.TGFb1-neg.DMSO"),
}.items():
    res = de(logcpm, grp[g1], grp[g2])
    results[name] = res
    sig = res[(res.q < 0.05) & (res.keep)]
    print("\n=== %s: %d genes tested (expressed), %d FDR<0.05" % (name, int(res.keep.sum()), len(sig)))
    panel = res[res.gene.isin(PANEL)].sort_values("p")
    print(panel.head(30).to_string(index=False))
    # pathway-level summary
    for label, genes in [("cholesterol", CHOL), ("lipogenesis", LIPO), ("HSC-activation", HSC)]:
        sub = res[res.gene.isin(genes) & res.keep]
        if len(sub) == 0:
            continue
        bg = res[res.keep]
        u, pu = stats.mannwhitneyu(sub.lfc, bg.lfc, alternative="two-sided")
        print("   %-16s n=%2d mean log2FC=%+.3f  median=%+.3f  Mann-Whitney p=%.3g" %
              (label, len(sub), sub.lfc.mean(), sub.lfc.median(), pu))
        results[name + "_" + label] = sub

logcpm.to_csv("/app/analysis/out/GSE307420_log2cpm.tsv", sep="\t")
for k, v in results.items():
    if isinstance(v, pd.DataFrame):
        v.to_csv("/app/analysis/out/GSE307420_%s.tsv" % k, sep="\t", index=False)

# ---------------- GSE247358 (mouse liver, DKO vs WT) ----------------
mus = pd.read_csv("/app/analysis/data/GSE247358_log2cpm.txt.gz", sep="\t")
mus = mus.dropna(subset=["geneID"])
mus = mus.set_index("geneID")
mus = mus[~mus.index.duplicated()]
wt = [c for c in mus.columns if c.startswith("DFGFP")]
dk = [c for c in mus.columns if c.startswith("DFCRE")]
print("\nGSE247358: %d genes x %d samples (WT %d, DKO %d)" % (mus.shape[0], mus.shape[1], len(wt), len(dk)))
res_m = de(mus, dk, wt)
sig_m = res_m[(res_m.q < 0.05)]
print("DKO vs WT: %d genes FDR<0.05" % len(sig_m))
mus_genes = [g.capitalize() if g.upper() in PANEL else g for g in PANEL]
panel_m = res_m[res_m.gene.isin(PANEL) | res_m.gene.isin([g.capitalize() for g in PANEL])]
print(panel_m.sort_values("p").head(30).to_string(index=False))
res_m.to_csv("/app/analysis/out/GSE247358_DKO_vs_WT.tsv", sep="\t", index=False)
for label, genes in [("cholesterol", CHOL), ("lipogenesis", LIPO)]:
    sub = res_m[res_m.gene.isin(genes) | res_m.gene.isin([g.capitalize() for g in genes])]
    sub = sub[sub.keep] if "keep" in sub else sub
    if len(sub):
        bg = res_m[res_m.keep]
        u, pu = stats.mannwhitneyu(sub.lfc, bg.lfc, alternative="two-sided")
        print("   mouse %-14s n=%2d mean log2FC=%+.3f median=%+.3f MW p=%.3g" %
              (label, len(sub), sub.lfc.mean(), sub.lfc.median(), pu))
