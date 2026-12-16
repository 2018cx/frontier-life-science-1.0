"""Link 1, part A: BUB1 dependency in DepMap 24Q4 (Chronos gene effect).

Inputs (raw-ish public files, DepMap 24Q4 Public on figshare):
  CRISPRGeneEffect.csv, Model.csv
Outputs under analysis/tables/ and analysis/figures/.
"""
import json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = "/app/data/raw/depmap/"
T = "/app/analysis/tables/"
F = "/app/analysis/figures/"
res = {}

ge = pd.read_csv(D + "CRISPRGeneEffect.csv", index_col=0, dtype={c: np.float32 for c in pd.read_csv(D + "CRISPRGeneEffect.csv", nrows=0).columns[1:]})
ge.columns = [c.split(" (")[0] for c in ge.columns]
print("gene-effect matrix", ge.shape, "lines with any data:", ge.notna().any(axis=1).sum())
model = pd.read_csv(D + "Model.csv", low_memory=False).set_index("ModelID")
model = model.reindex(ge.index)

is_mpm = (model.OncotreePrimaryDisease == "Pleural Mesothelioma").values
is_normal = (model.OncotreeLineage == "Normal").values
is_fibro = (model.OncotreeLineage == "Fibroblast").values
is_other_cancer = ~(is_mpm | is_normal | is_fibro)
print("MPM lines with a gene-effect profile:", int(is_mpm.sum()))
print("non-malignant (Normal lineage):", int(is_normal.sum()), "fibroblast lineage:", int(is_fibro.sum()))

genes = ["BUB1", "BUB1B", "BUB3", "TTK", "MAD1L1", "MAD2L1", "MAD2L2", "CDC20",
         "KNL1", "ZW10", "KNTC1", "ROD1", "CENPE", "CENPF", "PLK1", "AURKA",
         "AURKB", "KIF11", "KIF2C", "KIF4A", "CDK1", "CCNB1", "BIRC5", "TPX2"]
genes = [g for g in genes if g in ge.columns]

def summarize(g):
    x = ge[g]
    out = {}
    for name, mask in [("MPM", is_mpm), ("other_cancer", is_other_cancer),
                       ("normal_LCL", is_normal), ("fibroblast", is_fibro)]:
        v = x[mask].dropna()
        out[name] = dict(n=int(len(v)), median=float(v.median()), mean=float(v.mean()),
                         frac_below_minus_0_5=float((v < -0.5).mean()),
                         frac_below_minus_1=float((v < -1.0).mean()))
    a = x[is_mpm].dropna()
    b = x[is_other_cancer].dropna()
    u = stats.mannwhitneyu(a, b, alternative="less")
    # Cliff's delta: P(MPM < other) - P(MPM > other)
    gt = (a.values[:, None] < b.values[None, :]).mean()
    lt = (a.values[:, None] > b.values[None, :]).mean()
    out["test_MPM_vs_other_cancer"] = dict(median_diff=float(a.median() - b.median()),
                                           cliffs_delta=float(gt - lt),
                                           mannwhitney_p_less_dependent=float(u.pvalue))
    c = x[is_normal | is_fibro].dropna()
    u2 = stats.mannwhitneyu(a, c, alternative="less")
    gt = (a.values[:, None] < c.values[None, :]).mean()
    lt = (a.values[:, None] > c.values[None, :]).mean()
    out["test_MPM_vs_nonmalignant"] = dict(median_diff=float(a.median() - c.median()),
                                           cliffs_delta=float(gt - lt),
                                           mannwhitney_p_less_dependent=float(u2.pvalue))
    return out

for g in genes:
    res[g] = summarize(g)

g = "BUB1"
print(json.dumps(res[g], indent=1))
x = ge[g]
print("all lines: median %.3f, IQR %.3f..%.3f" % (x.median(), x.quantile(.25), x.quantile(.75)))
print("rank of BUB1 among all genes by median gene effect (1 = most essential):",
      int((ge.median() < x.median()).sum()) + 1, "of", ge.shape[1])

# Where does BUB1 sit within each MPM line's own dependency ranking?
ranks = pd.Series({m: (ge.loc[m].rank()[
               ge.columns.get_loc("BUB1")]) for m in ge.index[is_mpm]})
rank_table = pd.DataFrame({"BUB1_rank_among_genes": ranks})
rank_table["BUB1_gene_effect"] = x[is_mpm]
rank_table["CellLine"] = model.CellLineName[is_mpm]
rank_table["n_genes_scored"] = ge.loc[is_mpm].notna().sum(axis=1)
rank_table["BUB1_percentile"] = 100 * (rank_table.BUB1_rank_among_genes - 1) / rank_table.n_genes_scored
rank_table.sort_values("BUB1_gene_effect").to_csv(T + "depmap_BUB1_in_MPM_lines.csv")
print(rank_table.sort_values("BUB1_gene_effect").round(3).to_string())
res["BUB1_percentile_in_MPM_lines"] = dict(
    median=float(rank_table.BUB1_percentile.median()),
    min=float(rank_table.BUB1_percentile.min()), max=float(rank_table.BUB1_percentile.max()))

# Same within-line percentile for every lineage: is BUB1 unusually high-ranked in MPM?
grp = np.where(is_mpm, "MPM", np.where(is_normal, "Normal", np.where(is_fibro, "Fibroblast",
                     model.OncotreeLineage.fillna("unknown").values)))
pct = 100 * (ge.rank(axis=1) - 1) / (ge.notna().sum(axis=1) - 1).values[:, None]
pct = pd.DataFrame(pct, index=ge.index, columns=ge.columns)
pct_line = pd.DataFrame({"group": grp, "BUB1_pct": pct["BUB1"], "BUB1B_pct": pct["BUB1B"],
                         "PLK1_pct": pct["PLK1"] if "PLK1" in pct else np.nan})
pct_line = pct_line[pct_line.group.isin(
    pct_line.group.value_counts()[pct_line.group.value_counts() >= 15].index)]
by = pct_line.groupby("group").BUB1_pct.agg(["count", "median"])
by["median_diff_vs_MPM"] = by["median"] - by.loc["MPM", "median"]
by["rank_of_lineage_median_BUB1_pct"] = by["median"].rank()
by.sort_values("median").to_csv(T + "depmap_BUB1_percentile_by_lineage.csv")
print(by.sort_values("median").round(2).to_string())
res["BUB1_pct_by_lineage_MPM_rank"] = int(by["rank_of_lineage_median_BUB1_pct"]["MPM"])
res["n_lineages_compared"] = int(len(by))
print("MPM rank among lineages by within-line BUB1 percentile:", int(by["rank_of_lineage_median_BUB1_pct"]["MPM"]), "of", len(by))

# Co-dependency of BUB1 with spindle-checkpoint / mitotic genes across all lines
sub = ge[genes]
rho = sub.corrwith(sub["BUB1"], method="spearman").drop("BUB1").sort_values(ascending=False)
rho.to_csv(T + "depmap_BUB1_codespendency_spearman.csv")
print(rho.round(3).to_string())
res["codespendency_spearman"] = rho.round(4).to_dict()

# Place BUB1 among all genes: which genes track BUB1 dependency best genome-wide?
v = ge.drop(columns=[c for c in ["BUB1"] if c in ge.columns])
rho_all = v.corrwith(ge["BUB1"], method="spearman")
rho_all = rho_all.dropna().sort_values(ascending=False)
rho_all.head(40).to_csv(T + "depmap_BUB1_codespendency_top40_genomewide.csv")
print("top genome-wide BUB1 co-dependencies:")
print(rho_all.head(25).round(3).to_string())
res["codespendency_top"] = rho_all.head(25).round(4).to_dict()

json.dump(res, open(T + "depmap_dependency_summary.json", "w"), indent=1)

fig, ax = plt.subplots(figsize=(7, 4))
data = [ge["BUB1"][is_mpm].dropna(), ge["BUB1"][is_other_cancer].dropna(),
        ge["BUB1"][is_normal].dropna(), ge["BUB1"][is_fibro].dropna()]
ax.boxplot(data, widths=.6, showfliers=False)
for i, d in enumerate(data):
    ax.scatter(np.random.default_rng(0).normal(i + 1, .08, len(d)), d, s=8, alpha=.6)
ax.set_xticklabels([f"MPM\n(n={len(data[0])})", f"other cancers\n(n={len(data[1])})",
                    f"EBV-LCL 'Normal'\n(n={len(data[2])})", f"fibroblast\n(n={len(data[3])})"])
ax.set_ylabel("Chronos gene effect for BUB1 (24Q4)")
ax.axhline(0, color="grey", lw=.5)
ax.set_title("BUB1 dependency by lineage")
fig.tight_layout(); fig.savefig(F + "depmap_BUB1_gene_effect_by_group.png", dpi=150)
