"""Analysis of the independent single-cell cohort GSE135893 (see scrna_04 for extraction)."""
import json, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, "/app/analysis")
from geo_tools import bh
T = "/app/analysis/tables/"
pc = pd.read_csv(T + "scrna135893_percell.csv", index_col=0)
pc = pc[pc.umi > 0]
out = {}
ct = pc.groupby("celltype").agg(n=("tnik", "size"), frac_pos=("tnik", lambda x: (x > 0).mean()),
                                per10k=("tnik", "sum"), umi=("umi", "sum"))
ct["per10k"] = ct.per10k / ct.umi * 1e4
ct = ct.sort_values("per10k", ascending=False); ct.to_csv(T + "scrna135893_TNIK_by_celltype.csv")
print(ct.round(2).head(15).to_string()); print(ct[ct.index.str.contains("Fibro|Myofibro|Smooth|Mesothel|Pericyte")].round(2).to_string())
print(pc.groupby("population").apply(lambda d: pd.Series({"n": len(d), "frac_pos": (d.tnik > 0).mean(), "per10k": d.tnik.sum() / d.umi.sum() * 1e4})).round(3).to_string())
# subject-level per celltype, IPF vs control
pb = pc.groupby(["celltype", "Sample_Name", "Diagnosis"]).agg(n=("tnik", "size"), umi=("umi", "sum"), tnik=("tnik", "sum")).reset_index()
pb["per10k"] = pb.tnik / pb.umi * 1e4
rows = []
for k, d in pb.groupby("celltype"):
    d = d[d.Diagnosis.isin(["IPF", "Control"])]
    a = d[d.Diagnosis == "IPF"].per10k.values; b = d[d.Diagnosis == "Control"].per10k.values
    if len(a) >= 5 and len(b) >= 5:
        rb = (a[:, None] > b[None, :]).mean() + 0.5 * (a[:, None] == b[None, :]).mean()
        rows.append(dict(celltype=k, n_ipf=len(a), n_ctrl=len(b), median_ipf=np.median(a), median_ctrl=np.median(b), rank_biserial=2 * rb - 1,
                         p=stats.mannwhitneyu(a, b).pvalue))
r = pd.DataFrame(rows); r["q"] = bh(r.p); r = r.sort_values("p"); r.to_csv(T + "scrna135893_IPF_vs_control_by_celltype.csv", index=False)
print(r.round(3).head(12).to_string()); print(r[r.celltype.str.contains("Fibro|Myofib")].round(3).to_string())
# myofibroblast vs fibroblast paired by sample
piv = pb[pb.celltype.isin(["Myofibroblasts", "Fibroblasts", "PLIN2+ Fibroblasts", "HAS1 High Fibroblasts"])].pivot_table(index="Sample_Name", columns="celltype", values="per10k")
res = {}
for a in ["Myofibroblasts"]:
    for b in ["Fibroblasts", "PLIN2+ Fibroblasts", "HAS1 High Fibroblasts"]:
        d = piv[[a, b]].dropna()
        if len(d) >= 6:
            w = stats.wilcoxon(d[a], d[b])
            res[f"{a}_vs_{b}"] = dict(n=len(d), median_a=float(d[a].median()), median_b=float(d[b].median()), frac_a_gt_b=float((d[a] > d[b]).mean()), p=float(w.pvalue))
            print(f"paired {a} vs {b}: n={len(d)} medians {d[a].median():.2f} vs {d[b].median():.2f} frac a>b {(d[a]>d[b]).mean():.2f} p={w.pvalue:.3g}")
out["paired"] = res
# per-cell activation vs TNIK within fibroblast lineage, per subject
fib = pc[pc.celltype.str.contains("Fibroblast|Myofibroblast") & (pc.umi >= 1000)].copy()
fib["tnik_log"] = np.log1p(fib.tnik / fib.umi * 1e4); fib["act_log"] = np.log1p(fib.act_counts / fib.umi * 1e4)
rows = []
for (s, dis), d in fib.groupby(["Sample_Name", "Diagnosis"]):
    if len(d) < 20:
        continue
    r_t, r_a, r_u = (stats.rankdata(d[c].values) for c in ["tnik_log", "act_log", "umi"])
    Z = np.column_stack([np.ones(len(d)), r_u])
    et = r_t - Z @ np.linalg.lstsq(Z, r_t, rcond=None)[0]; ea = r_a - Z @ np.linalg.lstsq(Z, r_a, rcond=None)[0]
    pr, pp = stats.pearsonr(et, ea)
    rows.append(dict(subject=s, disease=dis, n=len(d), spearman=stats.spearmanr(d.tnik_log, d.act_log)[0], partial_rho=pr, p=pp))
R = pd.DataFrame(rows); R.to_csv(T + "scrna135893_percell_TNIK_vs_activation.csv", index=False)
for dis in ["Control", "IPF"]:
    x = R[R.disease == dis].partial_rho
    print(f"GSE135893 per-cell TNIK vs activation ({dis}): n={len(x)} median partial rho={x.median():.3f} frac>0={(x>0).mean():.2f} p={stats.wilcoxon(x).pvalue:.3g}")
    out[f"percell_{dis}"] = dict(n=int(len(x)), median_partial_rho=float(x.median()), frac_positive=float((x > 0).mean()), p=float(stats.wilcoxon(x).pvalue))
json.dump(out, open(T + "scrna135893_summary.json", "w"), indent=1)
