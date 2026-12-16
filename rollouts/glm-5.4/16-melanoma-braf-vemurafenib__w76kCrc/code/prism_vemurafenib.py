"""Vemurafenib sensitivity (PRISM repurposing 20Q2 secondary screen) stratified by
BRAF genotype called from genomic coordinates (DepMap 24Q2 MAF).

Input: replicate-collapsed log2 fold change vs DMSO (LFC) per cell line x treatment.
We convert LFC to viability = 2**LFC and integrate over log10 dose (trapezoid,
normalised to the common 8-point range 0.00061-10 uM) to obtain an AUC in [0,1].
"""
import re, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

P = "/app/data/raw/prism"
lfc = pd.read_csv(f"{P}/prism-repurposing-20q2-secondary-screen-replicate-collapsed-logfold-change.csv", index_col=0)
tinfo = pd.read_csv(f"{P}/prism-repurposing-20q2-secondary-screen-replicate-collapsed-treatment-info.csv")
print("LFC matrix", lfc.shape, "treatments", tinfo.shape)

meta = pd.read_csv("/app/analysis/tables/depmap_model_braf_class.csv", index_col=0)
failed = np.array(["FAILED" in i for i in lfc.index])
print("failed-strain rows:", failed.sum())
lfc = lfc[~failed]
mid = np.array([re.sub(r"^(PR500|PR300)_", "", i).split("_")[0] for i in lfc.index])
keep = np.isin(mid, meta.index.values)
lfc = lfc[keep]; mid = mid[keep]
print("cell lines (rows) with LFC and genotype:", len(lfc), " unique lines:", len(set(mid)),
      " rows duplicated across pools:", len(lfc) - len(set(mid)))
print(pd.crosstab(meta.loc[list(dict.fromkeys(mid)), "OncotreeLineage"].values == "Skin",
                  meta.loc[list(dict.fromkeys(mid)), "BRAF_class"].values))

tinfo["dose"] = tinfo.dose.astype(float)
# group columns by compound (broad id) and dose, pooling across plates
vis = 2.0 ** lfc.values
tinfo["col_idx"] = tinfo.column_name.map({c: i for i, c in enumerate(lfc.columns)})
print('treatments without LFC column:', tinfo.col_idx.isna().sum()); tinfo = tinfo[tinfo.col_idx.notna()]; tinfo.col_idx = tinfo.col_idx.astype(int)
order = np.argsort(tinfo.dose.values)
compounds = tinfo.broad_id.unique()
print("compounds", len(compounds))
aucs = np.full((len(lfc), len(compounds)), np.nan)
dose_grid = np.array([0.00061, 0.00244, 0.00977, 0.0391, 0.15625, 0.625, 2.5, 10.0])
logd = np.log10(dose_grid)
npts = np.zeros(len(compounds), int)
for k, b in enumerate(compounds):
    t = tinfo[tinfo.broad_id == b]
    curve = np.full((len(lfc), 8), np.nan)
    for j, d in enumerate(dose_grid):
        sel = np.isclose(t.dose.values[:, None], dose_grid[None, :], rtol=0.01, atol=0).any(axis=1)
        if sel.any():
            curve[:, j] = np.nanmean(vis[:, t.col_idx.values[sel]], axis=1)
    ok = ~np.isnan(curve).any(axis=1)
    npts[k] = 8
    if ok.sum() > 0:
        aucs[ok, k] = np.trapezoid(curve[ok], logd, axis=1) / (logd[-1] - logd[0])
auc = pd.DataFrame(aucs, index=lfc.index, columns=[str(tinfo[tinfo.broad_id == b].name.iloc[0]) + "|" + b for b in compounds])
auc.index = mid
auc.to_csv("/app/analysis/tables/prism_auc_all_compounds_by_pool.csv")
auc = auc.groupby(level=0).mean(numeric_only=True)
meta = meta.loc[auc.index]
auc.to_csv("/app/analysis/tables/prism_auc_all_compounds.csv")
print("unique lines with AUC and genotype:", len(auc))


def cliff(a, b):
    return 2 * (a[:, None] > b[None, :]).mean() + (a[:, None] == b[None, :]).mean() - 1  # Cliff's delta


def compare(col, case_mask, ctrl_mask):
    a = col[case_mask].dropna()
    b = col[ctrl_mask].dropna()
    return dict(n_case=len(a), n_ctrl=len(b), median_case=a.median(), median_ctrl=b.median(),
                frac_auc_lt_0p3_case=(a < 0.3).mean(), frac_auc_lt_0p3_ctrl=(b < 0.3).mean(),
                cliff_delta=cliff(a.values, b.values) if len(a) and len(b) else np.nan,
                p_mwu=mannwhitneyu(a, b).pvalue if len(a) > 2 and len(b) > 2 else np.nan)


vem = [c for c in auc.columns if c.startswith("vemurafenib|")]
rows = []
for cname in ["vemurafenib", "dabrafenib", "trametinib", "selumetinib"]:
    for c in [c for c in auc.columns if c.startswith(cname + "|")]:
        for scope, sm in [("Skin", (meta.OncotreeLineage == "Skin").values), ("All", np.ones(len(meta), bool))]:
            for ctrl_name, cm in [("BRAF_WT", meta.BRAF_class.values == "BRAF_WT"),
                                  ("BRAF_WT_NRAS_Q61", (meta.BRAF_class.values == "BRAF_WT") & meta.NRAS_Q61.values),
                                  ("BRAF_other", meta.BRAF_class.values == "BRAF_other")]:
                case = sm & (meta.BRAF_class.values == "V600E")
                r = compare(auc[c], case, sm & cm)
                r.update(drug=cname, broad_id=c.split("|")[1], scope=scope, comparison="V600E_vs_" + ctrl_name)
                rows.append(r)
res = pd.DataFrame(rows)
res.to_csv("/app/analysis/tables/prism_vemurafenib_by_genotype.csv", index=False)
pd.set_option("display.width", 250)
print(res.round(4).to_string())

# compound-wide ranking of selectivity for V600E lines (all lineages and skin)
for scope, sm in [("All", np.ones(len(meta), bool)), ("Skin", (meta.OncotreeLineage == "Skin").values)]:
    case = sm & (meta.BRAF_class.values == "V600E")
    ctrl = sm & (meta.BRAF_class.values == "BRAF_WT")
    delta, kept = [], []
    for c in auc.columns:
        a, b = auc[c].values[case], auc[c].values[ctrl]
        a, b = a[~np.isnan(a)], b[~np.isnan(b)]
        if len(a) >= 10 and len(b) >= (5 if scope == "Skin" else 20):
            delta.append(np.median(b) - np.median(a))  # positive = V600E lines more sensitive
            kept.append(c)
    r = pd.DataFrame({"compound": kept, "median_auc_WT_minus_V600E": delta}).sort_values("median_auc_WT_minus_V600E", ascending=False).reset_index(drop=True)
    r["rank"] = np.arange(1, len(r) + 1)
    r.to_csv(f"/app/analysis/tables/prism_compound_selectivity_rank_{scope}.csv", index=False)
    if len(r) == 0:
        print(f"\n[{scope}] no compounds passed the size filter"); continue
    print(f"\n[{scope}] compounds ranked by V600E-selectivity (n={len(r)}); vemurafenib rows:")
    print(r[r.compound.str.startswith(("vemurafenib|", "dabrafenib|", "trametinib|"))].to_string())
    print(r.head(10).to_string())
