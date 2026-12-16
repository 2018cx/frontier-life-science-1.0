"""Link 1, single-cell analysis of GSE136831 (raw counts; 32 IPF / 28 control / 18 COPD subjects).
1. Which lung cell types express TNIK (fraction of cells, counts per 10k UMI, pseudobulk CPM).
2. IPF vs control within each cell type (subject-level; cells are not treated as replicates).
3. Composition model: does the change in cell-type proportions alone predict the direction of the bulk-lung change?
4. Independent Leiden re-clustering of Stromal cells (not using the authors' subclass labels), marker annotation,
   TNIK in myofibroblast-like vs quiescent-fibroblast-like clusters (paired by subject), IPF vs control per cluster.
5. Per-cell association between TNIK and a fibroblast activation score, computed within subject and
   with total UMI partialled out.
Outputs: tables/scrna_*.csv/json
"""
import json, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
sys.path.insert(0, "/app/analysis")
from geo_tools import bh

T = "/app/analysis/tables/"
Z = np.load(T + "scrna_extract.npz", allow_pickle=True)
meta = pd.read_csv("/app/data/raw/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
genes = Z["genes"]; gsym = Z["gene_sym"]; sym2i = {}
for _i, _s in enumerate(gsym):
    sym2i.setdefault(_s, _i)
PB = sp.csr_matrix((Z["pb_data"], Z["pb_indices"], Z["pb_indptr"]), shape=tuple(Z["pb_shape"]))
gn = pd.Series(Z["grp_names"]).str.split("\\|", expand=True).rename(columns={0: "subclass", 1: "subject", 2: "disease"})
gn["ncells"] = meta.groupby(meta.Subclass_Cell_Identity.astype(str) + "|" + meta.Subject_Identity.astype(str) + "|" +
                            meta.Disease_Identity.astype(str)).size().reindex(Z["grp_names"]).values
gn["cat"] = meta.groupby(meta.Subclass_Cell_Identity.astype(str) + "|" + meta.Subject_Identity.astype(str) + "|" +
                         meta.Disease_Identity.astype(str)).CellType_Category.first().reindex(Z["grp_names"]).values
gn["umi"] = meta.groupby(meta.Subclass_Cell_Identity.astype(str) + "|" + meta.Subject_Identity.astype(str) + "|" +
                         meta.Disease_Identity.astype(str)).nUMI.sum().reindex(Z["grp_names"]).values
out = {}
ti = sym2i["TNIK"]
gn["tnik_counts"] = PB[:, ti].toarray().ravel()
gn["tnik_per10k"] = gn.tnik_counts / gn.umi * 1e4
gn["tnik_cpm"] = gn.tnik_counts / gn.umi * 1e6
# ---------- 1. cell-type localisation ----------
tn = Z["tnik_count"]; ncells = len(tn)
frac = pd.Series(tn > 0).groupby(meta.Subclass_Cell_Identity.values).mean()
per10k = pd.Series(tn).groupby(meta.Subclass_Cell_Identity.values).sum() / meta.groupby("Subclass_Cell_Identity").nUMI.sum() * 1e4
ct = pd.DataFrame({"n_cells": meta.Subclass_Cell_Identity.value_counts(), "frac_TNIK_pos": frac, "TNIK_per10k_UMI": per10k})
ct["category"] = meta.groupby("Subclass_Cell_Identity").CellType_Category.first()
ct = ct.sort_values("TNIK_per10k_UMI", ascending=False)
ct.to_csv(T + "scrna_TNIK_by_celltype.csv")
print(ct.round(3).to_string())
catct = pd.DataFrame({"frac_TNIK_pos": pd.Series(tn > 0).groupby(meta.CellType_Category.values).mean(),
                      "TNIK_per10k_UMI": pd.Series(tn).groupby(meta.CellType_Category.values).sum() /
                      meta.groupby("CellType_Category").nUMI.sum() * 1e4,
                      "mean_TNIK_per_cell": pd.Series(tn).groupby(meta.CellType_Category.values).mean()})
print(catct.round(3).to_string())
out["by_category"] = catct.round(5).to_dict()

# ---------- 2. IPF vs control per category / subclass (subject level) ----------
rows = []
for key, d in gn.groupby(["cat", "subclass"]):
    d = d[d.disease.isin(["IPF", "Control"])]
    a = d[d.disease == "IPF"].tnik_per10k.values; b = d[d.disease == "Control"].tnik_per10k.values
    if len(a) >= 5 and len(b) >= 5:
        u = stats.mannwhitneyu(a, b)
        rb = (a[:, None] > b[None, :]).mean() + 0.5 * (a[:, None] == b[None, :]).mean()
        rows.append(dict(category=key[0], subclass=key[1], n_ipf=len(a), n_ctrl=len(b), median_ipf=np.median(a),
                         median_ctrl=np.median(b), log2_ratio=np.log2(np.median(a) / np.median(b)),
                         rank_biserial=2 * rb - 1, p=u.pvalue))
ipfctl = pd.DataFrame(rows); ipfctl["q"] = bh(ipfctl.p); ipfctl = ipfctl.sort_values("p")
ipfctl.to_csv(T + "scrna_TNIK_IPF_vs_control_by_celltype.csv", index=False)
print(ipfctl.round(3).head(25).to_string())
print("fibroblast-lineage rows:\n", ipfctl[ipfctl.subclass.str.contains("Fibro|Pericyte|Smooth|Mesothel|Subpleural", regex=True)].round(3).to_string())

# ---------- 3. composition model ----------
comp = meta.groupby(["Disease_Identity", "Subject_Identity", "CellType_Category"]).size().unstack(fill_value=0)
comp = comp.div(comp.sum(1), axis=0)
mean_comp = comp.groupby(level=0).mean()
mean_expr_cat = catct["mean_TNIK_per_cell"]
for dis in ["Control", "IPF"]:
    pred = (mean_comp.loc[dis] * mean_expr_cat.reindex(mean_comp.columns)).sum()
    print(f"composition model {dis}: predicted TNIK counts per cell summed over categories = {pred:.3f}; "
          f"fractions = {mean_comp.loc[dis].round(3).to_dict()}")
# restrict to cells retained in the IPF-vs-control comparison (excluding multiplets)
out["composition_model"] = {dis: float((mean_comp.loc[dis] * mean_expr_cat.reindex(mean_comp.columns)).sum()) for dis in ["Control", "IPF"]}
out["composition_model_log2_ratio"] = float(np.log2(out["composition_model"]["IPF"] / out["composition_model"]["Control"]))
print("composition-predicted log2(IPF/Control) of bulk TNIK:", out["composition_model_log2_ratio"])
json.dump(out, open(T + "scrna_01_summary.json", "w"), indent=1, default=float)
gn.to_csv(T + "scrna_pseudobulk_groups.csv", index=False)
