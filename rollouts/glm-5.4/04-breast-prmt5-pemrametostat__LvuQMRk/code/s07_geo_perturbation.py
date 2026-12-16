"""Link 2, part D: cellular perturbation readout from public raw counts.
GSE209753: HTSeq gene counts, A375 and CHL1 cells, DMSO vs 500 nM GSK3326595 (pemrametostat, 72 h)
vs palbociclib.  Two replicates per condition.  We compute log2 fold changes for
pemrametostat vs DMSO and palbociclib vs DMSO in each line, then ask:
  (1) how many genes move strongly,
  (2) whether the pemrametostat responses of the two lines agree with each other more than
      either agrees with the palbociclib response (same-target consistency vs off-target noise),
  (3) whether PRMT5 itself or RB-pathway/E2F genes change.
"""
import json, re
import numpy as np
import pandas as pd

X = pd.read_excel("/app/data/raw/geo/GSE209753_HTSeq_matrix_new.xlsx", index_col=0)
meta = open("/app/data/raw/geo/GSE209753_samples.txt").read()
print(X.shape, list(X.columns))
def cond(c):
    t = c.lower()
    line = "A375" if "a375" in t else ("CHL1" if "chl1" in t else "?")
    if "cdk4" in t or "pd991" in t:
        arm = "palbociclib"
    elif "prmt5" in t or "ctx" in t:
        arm = "pemrametostat"
    elif "dmso" in t or "control" in t or "splice19" in t:
        arm = "DMSO"
    else:
        arm = "?"
    days = "6d" if ("6 days" in t or "6d" in t) else "72h"
    return line, arm, days
cols = pd.DataFrame([cond(c) for c in X.columns], index=X.columns, columns=["line", "arm", "time"])
print(cols)
keep = cols[(cols.time == "72h") & cols.line.isin(["A375", "CHL1"])].index
X = X[keep].apply(pd.to_numeric, errors="coerce").dropna()
X = X[~X.index.str.startswith("__")]
cpm = X / X.sum() * 1e6
lg = np.log2(cpm + 1)
out = {}
fc = {}
for line in ["A375"]:  # CHL1 samples have no count table in the supplement (BAM-level only)
    for arm in ["pemrametostat", "palbociclib"]:
        a = cols.index[(cols.line == line) & (cols.arm == arm) & (cols.time == "72h")]
        d = cols.index[(cols.line == line) & (cols.arm == "DMSO") & (cols.time == "72h")]
        fc[(line, arm)] = lg[a].mean(1) - lg[d].mean(1)
        out[f"{line}_{arm}_vs_DMSO"] = {
            "n_treated": int(len(a)), "n_control": int(len(d)),
            "genes_abs_log2FC_gt1": int((fc[(line, arm)].abs() > 1).sum()),
            "genes_abs_log2FC_gt2": int((fc[(line, arm)].abs() > 2).sum()),
            "sd_of_log2FC_all_genes": round(float(fc[(line, arm)].std()), 3)}
def r(k1, k2):
    return round(float(np.corrcoef(fc[k1], fc[k2])[0, 1]), 3)
out["concordance"] = {"pemrametostat_vs_palbociclib_A375": r(("A375", "pemrametostat"), ("A375", "palbociclib"))}
out["note"] = ("two replicates per condition; no valid per-gene p-values are claimed; only A375 has a count table; "
               "no PRMT5-knockdown comparator is present in this series, so on-target attribution is not possible from these data")
genes = ["PRMT5", "WDR77", "RB1", "E2F1", "E2F3", "CCNE1", "CCND1", "CDKN1A", "MDM4", "TP53", "MTAP", "ESR1"]
out["selected_genes_log2FC"] = {g: {f"{k[0]}_{k[1]}": round(float(fc[k].get(g, np.nan)), 2) for k in fc} for g in genes}
top = fc[("A375", "pemrametostat")].abs().sort_values(ascending=False).head(25).index.tolist()
out["top_moved_genes_A375_pemrametostat"] = {g: round(float(fc[("A375", "pemrametostat")][g]), 2) for g in top}
json.dump(out, open("/app/analysis/tables/geo_perturbation_results.json", "w"), indent=1)
pd.DataFrame({f"{k[0]}_{k[1]}": v for k, v in fc.items()}).to_csv("/app/analysis/tables/GSE209753_log2FC.csv")
print(json.dumps(out, indent=1))
