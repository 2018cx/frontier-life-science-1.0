"""Link 1, expression context (association only).
A. GSE117668 series matrix (RMA-normalised, Affymetrix Entrez CDF v21): untreated (NI)
   samples: 12 MPM cell lines vs 1 healthy mesothelial culture + 3 other healthy cultures.
B. DepMap 24Q4 RNA-seq (log2 TPM+1): BUB1 in MPM lines vs all other lines.
"""
import gzip, json
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

T = "/app/analysis/tables/"
res = {}
rows = []
for l in gzip.open("/app/data/raw/gse117668/GSE117668_series_matrix.txt.gz", "rt"):
    if l.startswith("!Sample_title"):
        titles = [x.strip('"') for x in l.rstrip("\n").split("\t")[1:]]
    elif l.startswith('"ID_REF"'):
        header = l.rstrip("\n").split("\t")
    elif l.startswith('"'):
        rows.append(l.rstrip("\n").split("\t"))
    elif l.startswith("!series_matrix_table_end"):
        break
gsm = [x.strip('"') for x in header[1:]]
mat = pd.DataFrame([[float(x) for x in r[1:]] for r in rows], index=[r[0].strip('"') for r in rows], columns=gsm)
ann = pd.DataFrame([l.rstrip("\n").split(" | ", 1) for l in open(T + "gse117668_NI_sample_annotation.txt")],
                   columns=["gsm_title", "desc"])
ann[["gsm", "title"]] = ann.gsm_title.str.split(" ", n=1, expand=True)
ann["ct"] = ann.desc.str.extract(r"cell type: ([^;]+)")
ann = ann.set_index("gsm")
mat = mat[ann.index]
print("matrix:", mat.shape, "| untreated samples:", len(ann))
print(ann.ct.value_counts().to_dict())

genes = {"BUB1": "699_at", "BUB1B": "701_at", "PLK1": "5347_at", "MAD2L1": "4085_at", "KIF11": "3832_at",
         "MKI67": "4288_at", "GAPDH": "2597_at", "ACTB": "60_at"}
genes = {k: v for k, v in genes.items() if v in mat.index}
mpm = ann.index[ann.ct == "MPM cell line"]
hmeso = ann.index[ann.ct == "peritoneal mesothelial cells"]
hother = ann.index[ann.ct.isin(["lung epithelial cells", "fibroblasts", "endothelial cells"])]
tab = pd.DataFrame({"MPM_lines_mean": mat.loc[list(genes.values()), mpm].mean(axis=1).values,
                    "MPM_lines_min": mat.loc[list(genes.values()), mpm].min(axis=1).values,
                    "MPM_lines_max": mat.loc[list(genes.values()), mpm].max(axis=1).values,
                    "healthy_mesothelial_n1": mat.loc[list(genes.values()), hmeso].mean(axis=1).values,
                    "healthy_other_mean_n3": mat.loc[list(genes.values()), hother].mean(axis=1).values},
                   index=list(genes.keys())).round(2)
print(tab.to_string())
tab.to_csv(T + "gse117668_BUB1_family_expression_MPM_vs_healthy.csv")
res["gse117668_table"] = tab.to_dict()
res["gse117668_n_MPM"] = int(len(mpm)); res["gse117668_n_healthy_mesothelial"] = int(len(hmeso))
for g in ["BUB1", "BUB1B", "PLK1", "GAPDH"]:
    v = mat.loc[genes[g], mpm]
    h = mat.loc[genes[g], hmeso].iloc[0]
    res[f"gse117668_{g}_MPM_lines_above_healthy_mesothelial"] = f"{int((v > h).sum())} of {len(v)}"
    print(g, "MPM lines above the single healthy mesothelial culture: %d of %d" % ((v > h).sum(), len(v)))

# ---------------- B. DepMap expression ----------------
_cols = pd.read_csv("/app/data/raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=0).columns
_want = {"BUB1 (699)", "BUB1B (701)", "PLK1 (5347)", "MAD2L1 (4085)", "TOP2A (7153)"}
ex = pd.read_csv("/app/data/raw/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0,
                 usecols=[i for i, c in enumerate(_cols) if i == 0 or c in _want])
ex.columns = [c.split(" (")[0] for c in ex.columns]
model = pd.read_csv("/app/data/raw/depmap/Model.csv", low_memory=False).set_index("ModelID").reindex(ex.index)
grp = np.where(model.OncotreePrimaryDisease == "Pleural Mesothelioma", "MPM",
               np.where(model.OncotreeLineage == "Fibroblast", "Fibroblast",
               np.where(model.OncotreeLineage == "Normal", "Normal_LCL", "OtherCancer")))
e = ex.copy(); e["grp"] = grp
et = e.groupby("grp")[["BUB1", "BUB1B", "PLK1", "TOP2A"]].agg(["count", "median"]).round(2)
print(et.to_string())
et.to_csv(T + "depmap_BUB1_expression_by_group.csv")
res["depmap_BUB1_expression_median_log2TPM"] = e.groupby("grp").BUB1.median().round(3).to_dict()
res["depmap_BUB1_expression_n"] = e.groupby("grp").BUB1.count().astype(int).to_dict()
m = e.BUB1[e.grp == "MPM"].dropna(); o = e.BUB1[e.grp == "OtherCancer"].dropna()
u = stats.mannwhitneyu(m, o)
res["depmap_BUB1_MPM_vs_other_cancer"] = dict(median_diff=round(float(m.median() - o.median()), 3), p=float(u.pvalue))
print("DepMap BUB1 expression MPM vs other cancers: median diff %.3f, Mann-Whitney p = %.3g" % (m.median() - o.median(), u.pvalue))
pct = 100 * ex["BUB1"].rank(pct=True)
res["depmap_BUB1_expression_percentile_MPM_lines"] = pct[e.grp == "MPM"].dropna().describe().round(1).to_dict()
print("BUB1 expression percentile of MPM lines among all lines:", res["depmap_BUB1_expression_percentile_MPM_lines"])
fig, ax = plt.subplots(figsize=(6, 4))
ax.scatter(ex["TOP2A"], ex["BUB1"], s=5, c=np.where(e.grp == "MPM", "tab:red", "lightgrey"))
ax.set_xlabel("TOP2A log2(TPM+1)"); ax.set_ylabel("BUB1 log2(TPM+1)")
ax.set_title("BUB1 expression vs proliferation marker (red = MPM)")
fig.tight_layout(); fig.savefig("/app/analysis/figures/depmap_BUB1_vs_MKI67.png", dpi=150)
json.dump(res, open(T + "expression_summary.json", "w"), indent=1, default=float)
