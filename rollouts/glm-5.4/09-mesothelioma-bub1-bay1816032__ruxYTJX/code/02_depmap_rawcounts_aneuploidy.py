"""Link 1, parts B-D.
B: raw Avana guide read counts -> per-guide depletion in MPM lines vs non-targeting
   and positive-control guides.
C: merged-screen (all libraries) Chronos gene effect in non-malignant lines.
D: aneuploidy (gene-level copy number) vs BUB1 dependency; growth-rate adjustment.
"""
import json, re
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
model = pd.read_csv(D + "Model.csv", low_memory=False).set_index("ModelID")
mpm_ids = model.index[model.OncotreePrimaryDisease == "Pleural Mesothelioma"]

# ---------------- B: raw counts ----------------
hdr = pd.read_csv(D + "AvanaRawReadcounts.csv", nrows=0).columns[1:]
gm = pd.read_csv(D + "AvanaGuideMap.csv")
gm["gene"] = gm.Gene.str.split(" ").str[0]
print("guide-map gene labels without a parenthesised Entrez id:",
      gm.gene[~gm.Gene.str.contains(r"\(", na=False)].value_counts().to_dict())
ctrl_labels = gm.gene[~gm.Gene.str.contains(r"\(", na=False)].unique().tolist()

def col_key(c):
    return re.sub(r"[-_\s]", "", c.split("-311")[0].split(" Rep")[0]).upper()

name_to_ids = {}
for i in model.index:
    for n in {model.CellLineName[i], model.CCLEName[i]}:
        if isinstance(n, str):
            name_to_ids[re.sub(r"[-_\s]", "", n).upper()] = i
mpm_keys = {re.sub(r"[-_\s]", "", model.CellLineName[i]).upper() for i in mpm_ids}
pcols = [c for c in hdr if c.startswith("pDNA")]
scols = [c for c in hdr if not c.startswith("pDNA") and col_key(c) in mpm_keys]
print("MPM screen columns found:", len(scols), "pDNA columns:", pcols)
allh = pd.read_csv(D + "AvanaRawReadcounts.csv", nrows=0).columns
keep = [allh[0]] + [c for c in allh[1:] if c in set(pcols) | set(scols)]
rc = pd.read_csv(D + "AvanaRawReadcounts.csv", usecols=keep, index_col=0)
rc.index = rc.index.str.strip()
print("guide-map rows:", len(gm), "unique sgRNAs:", gm.sgRNA.nunique())
gm = gm.assign(one=gm.nAlignments.astype(str) == "1.0").sort_values("one", ascending=False).drop_duplicates("sgRNA").set_index("sgRNA")
gm.index = gm.index.str.strip()
gene = gm.Gene.reindex(rc.index)
gene_naive = gm.gene.reindex(rc.index)

# match each screen to its library batch (suffix _Avana-N) and use that batch's pDNA
pmap = {}
for c in pcols:
    pmap[c.split("_")[-1]] = c
lfc = pd.DataFrame(index=rc.index, columns=scols, dtype=float)
for c in scols:
    batch = c.split("_")[-1]
    p = pmap.get(batch, pcols[0])
    lfc[c] = np.log2(rc[c] + 1) - np.log2(rc[p] + 1)
    lfc[c] -= lfc[c][gene.str.contains(r"^INTERGENIC", na=False)].median()

def set_lfc(label_regex):
    m = gene.str.contains(label_regex, na=False, regex=True)
    return lfc[m.values]
rows = []
sets = {"BUB1": "^BUB1 \\(699\\)", "BUB1B": "^BUB1B \\(701\\)", "PLK1": "^PLK1 \\(5347\\)",
        "MAD2L1": "^MAD2L1 \\(4085\\)", "RPA3": "^RPA3 \\(6119\\)",
        "non-targeting": "^INTERGENIC"}
for c in scols:
    key = col_key(c)
    r = {"column": c, "ModelID": name_to_ids.get(key), "passage": __import__("re").search(r"[-_]p(\d)", c).group(1) if __import__("re").search(r"[-_]p(\d)", c) else np.nan}
    for s, rg in sets.items():
        v = set_lfc(rg)[c].dropna()
        r[s] = v.median()
        r[s + "_n"] = len(v)
    rows.append(r)
cnt = pd.DataFrame(rows)
cnt["CellLine"] = model.CellLineName.reindex(cnt.ModelID).values
cnt.to_csv(T + "avana_raw_guide_lfc_MPM_lines.csv", index=False)
print(cnt[["CellLine", "passage", "BUB1", "BUB1B", "PLK1", "MAD2L1", "RPA3", "non-targeting"]].round(2).to_string())
res["raw_counts_MPM_median_LFC"] = {s: float(cnt[s].median()) for s in sets}
res["raw_counts_MPM_n_screen_columns"] = int(len(cnt))
for s in ["BUB1", "PLK1", "RPA3"]:
    w = stats.wilcoxon(cnt[s], cnt["non-targeting"])
    res[f"raw_counts_{s}_vs_nonTargeting_wilcoxon_p"] = float(w.pvalue)
    res[f"raw_counts_{s}_below_nonTargeting_in_n_lines"] = int((cnt[s] < cnt["non-targeting"]).sum())

fig, ax = plt.subplots(figsize=(7, 4))
ax.scatter(cnt["non-targeting"], cnt["BUB1"], c=cnt.passage.astype(float), cmap="viridis")
for _, r in cnt.iterrows():
    ax.annotate(r.CellLine, (r["non-targeting"], r.BUB1), fontsize=6)
lim = [cnt[["non-targeting", "BUB1", "PLK1"]].min().min() - .2, .5]
ax.plot(lim, lim, "k--", lw=.5)
ax.scatter(cnt["non-targeting"], cnt["PLK1"], marker="x", c="grey", label="PLK1 guides (mitotic positive control)")
ax.set_xlabel("median LFC, non-targeting guides (pDNA -> endpoint)")
ax.set_ylabel("median LFC, gene guides")
ax.set_title("Avana raw counts, MPM lines")
ax.legend(fontsize=7)
fig.tight_layout(); fig.savefig(F + "avana_raw_guide_depletion_MPM.png", dpi=150)

# ---------------- C: merged screens, non-malignant lines ----------------
se = pd.read_csv(D + "ScreenGeneEffect.csv", index_col=0)
se.columns = [c.split(" (")[0] for c in se.columns]
smap = pd.read_csv(D + "CRISPRScreenMap.csv").set_index("ScreenID").ModelID
se.index = smap.reindex(se.index).values
print("merged screen: rows", len(se), "mapped to a ModelID:", se.index.notna().sum())
m2 = model.reindex(se.index)
grp = np.where(m2.OncotreePrimaryDisease == "Pleural Mesothelioma", "MPM",
       np.where(m2.OncotreeLineage == "Normal", "Normal",
       np.where(m2.OncotreeLineage == "Fibroblast", "Fibroblast", "OtherCancer")))
tab = {}
for s in ["BUB1", "BUB1B", "PLK1", "MAD2L1", "RPA3"]:
    tab[s] = pd.Series(se[s].values).groupby(grp).agg(["count", "median"])
    tab[s] = tab[s].reindex(["MPM", "OtherCancer", "Normal", "Fibroblast"])
big = pd.concat(tab, axis=1)
big.to_csv(T + "screen_gene_effect_by_group.csv")
print(big.round(3).to_string())
res["merged_screen_BUB1_median"] = big["BUB1"]["median"].round(4).to_dict()
res["merged_screen_BUB1_n"] = {k: (None if pd.isna(v) else int(v)) for k, v in big["BUB1"]["count"].items()}
b = se["BUB1"]
nonmal = b[np.isin(grp, ["Normal", "Fibroblast"])].dropna()
mpmv = b[np.array(grp) == "MPM"].dropna()
res["merged_screen_BUB1_MPM_vs_nonmalignant_mannwhitney_p_two_sided"] = float(
    stats.mannwhitneyu(mpmv, nonmal).pvalue) if len(nonmal) >= 5 else float("nan")
res["merged_screen_BUB1_MPM_vs_nonmalignant_median_diff"] = float(mpmv.median() - nonmal.median())

# ---------------- D: aneuploidy and growth rate ----------------
cn = pd.read_csv(D + "OmicsCNSegmentsProfile.csv", index_col=0)
cn = cn.reindex(se.index)
med = cn.median(axis=1)
rel = cn.sub(med, axis=0)
fga = (rel.abs() > 0.2).mean(axis=1)
grow = pd.read_csv(D + "CRISPRInferredModelGrowthRate.csv", index_col=0).iloc[:, 0]
grow = grow.reindex(se.index)
df = pd.DataFrame({"BUB1": b, "fga": fga, "growth": grow,
                   "group": grp, "lineage": m2.OncotreeLineage.values}).dropna(subset=["BUB1"])
df["fga"] = df.fga.fillna(np.nan)
lin = df.groupby("lineage").fga.agg(["count", "median"]).sort_values("median", ascending=False)
lin["rank_FGA"] = lin["median"].rank(ascending=False)
lin.to_csv(T + "aneuploidy_fraction_genome_altered_by_lineage.csv")
print(lin.round(3).to_string())
res["FGA_MPM_median_rank"] = int(lin.loc["Pleura", "rank_FGA"])
res["n_lineages_FGA"] = int(len(lin))
d2 = df.dropna(subset=["fga"])
rho = stats.spearmanr(d2.BUB1, d2.fga)
print("all lines: Spearman BUB1 gene effect vs FGA rho=%.3f p=%.2g (n=%d)" % (rho.statistic, rho.pvalue, len(d2)))
res["BUB1_vs_FGA_all_lines"] = dict(rho=float(rho.statistic), p=float(rho.pvalue), n=int(len(d2)))
# partial correlation controlling for growth rate (rank-based, on residuals of ranks)
rr = d2[["BUB1", "fga", "growth"]].dropna().rank()
def resid(y, x):
    x = np.c_[np.ones(len(x)), x]
    return y - x @ np.linalg.lstsq(x, y, rcond=None)[0]
pr = np.corrcoef(resid(rr.BUB1.values, rr.growth.values), resid(rr.fga.values, rr.growth.values))[0, 1]
res["BUB1_vs_FGA_partial_given_growth"] = dict(r=float(pr), n=int(len(rr)))
print("partial (given growth rate) rank correlation BUB1 vs FGA: r=%.3f n=%d" % (pr, len(rr)))
g = stats.spearmanr(rr.BUB1, rr.growth)
res["BUB1_vs_growth_all_lines"] = dict(rho=float(g.statistic), p=float(g.pvalue))
print("BUB1 gene effect vs growth rate: rho=%.3f p=%.2g" % (g.statistic, g.pvalue))
dm = d2[d2.group == "MPM"]
if len(dm) >= 5:
    rm = stats.spearmanr(dm.BUB1, dm.fga)
    res["BUB1_vs_FGA_MPM_lines"] = dict(rho=float(rm.statistic), p=float(rm.pvalue), n=int(len(dm)))
    print("MPM lines only: Spearman BUB1 vs FGA rho=%.3f p=%.3f n=%d" % (rm.statistic, rm.pvalue, len(dm)))
res["FGA_by_group_median"] = df.groupby("group").fga.median().round(4).to_dict()
res["FGA_by_group_n"] = df.groupby("group").fga.count().astype(int).to_dict()
print(df.groupby("group").fgg if False else df.groupby("group").fga.describe().round(3).to_string())
df.to_csv(T + "depmap_BUB1_fga_growth_per_line.csv")

fig, axs = plt.subplots(1, 2, figsize=(10, 4))
for gname, c in [("MPM", "tab:red"), ("OtherCancer", "grey"), ("Normal", "tab:green"), ("Fibroblast", "tab:orange")]:
    dd = df[df.group == gname]
    axs[0].scatter(dd.fga, dd.BUB1, s=10, c=c, label=f"{gname} (n={len(dd)})", alpha=.7)
axs[0].set_xlabel("fraction of genes with |log2 CN ratio| > 0.2")
axs[0].set_ylabel("BUB1 Chronos gene effect")
axs[0].legend(fontsize=7); axs[0].set_title("Aneuploidy vs BUB1 dependency")
dd = df.dropna(subset=["growth"])
axs[1].scatter(dd.growth, dd.BUB1, s=8, c=np.where(dd.group == "MPM", "tab:red", "grey"))
axs[1].set_xlabel("inferred growth rate (doublings/day)")
axs[1].set_ylabel("BUB1 Chronos gene effect")
axs[1].set_title("Proliferation vs BUB1 dependency (red = MPM)")
fig.tight_layout(); fig.savefig(F + "depmap_BUB1_aneuploidy_growth.png", dpi=150)
json.dump(res, open(T + "depmap_rawcounts_aneuploidy_summary.json", "w"), indent=1, default=float)
