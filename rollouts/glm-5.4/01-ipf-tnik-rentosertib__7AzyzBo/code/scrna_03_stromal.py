"""Link 1, single-cell: independent re-clustering of the 7,542 Stromal cells from GSE136831 (raw counts),
marker-based annotation (authors' subclass labels are NOT used for clustering), and TNIK vs activation state.
Outputs: tables/scrna_stromal_*.csv/json, figures/scrna_stromal.png
"""
import json, sys
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import igraph, leidenalg
sys.path.insert(0, "/app/analysis")
from geo_tools import bh

T = "/app/analysis/tables/"
Z = np.load(T + "scrna_extract.npz", allow_pickle=True)
X = sp.csr_matrix((Z["st_data"], Z["st_indices"], Z["st_indptr"]), shape=tuple(Z["st_shape"]))
cells = Z["stromal_cells"]; gsym = Z["gene_sym"]; genes = Z["genes"]
meta_all = pd.read_csv("/app/data/raw/GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz", sep="\t")
meta = meta_all.iloc[cells].reset_index(drop=True)
sym2i = {}
for i, s in enumerate(gsym):
    sym2i.setdefault(s, i)
tot = np.asarray(X.sum(1)).ravel()
print("stromal cells", X.shape, "median UMI", np.median(tot), "subjects", meta.Subject_Identity.nunique(),
      "disease", meta.Disease_Identity.value_counts().to_dict())

# normalise
Xn = sp.diags(1e4 / tot) @ X
Xl = Xn.copy(); Xl.data = np.log1p(Xl.data)
mu = np.asarray(Xl.mean(0)).ravel(); mu2 = np.asarray(Xl.multiply(Xl).mean(0)).ravel()
var = mu2 - mu ** 2
expressed = (np.asarray((X > 0).sum(0)).ravel() >= 20)
# dispersion, binned by mean
disp = np.full(len(mu), -np.inf); ok = expressed & (mu > 0)
disp[ok] = np.log(var[ok] / mu[ok])
bins = pd.cut(mu[ok], 20)
d = pd.Series(disp[ok]); z = (d - d.groupby(bins).transform("mean")) / d.groupby(bins).transform("std")
hv = np.where(ok)[0][np.argsort(-z.values)[:1500]]
print("HVG selected", len(hv))
P = PCA(n_components=40, random_state=0).fit_transform(Xl[:, hv].toarray())
nn = NearestNeighbors(n_neighbors=15).fit(P)
_, idx = nn.kneighbors(P)
edges = [(int(i), int(j)) for i in range(len(idx)) for j in idx[i, 1:]]
g = igraph.Graph(n=len(P), edges=list(set([(min(e), max(e)) for e in edges])))
g.es["weight"] = 1.0
part = leidenalg.find_partition(g, leidenalg.RBConfigurationVertexPartition, resolution_parameter=0.6, seed=1, weights="weight")
cl = np.array(part.membership)
print("clusters:", np.bincount(cl))

# markers for annotation
MK = {"myofibroblast": ["ACTA2", "TAGLN", "MYL9", "POSTN", "CTHRC1", "SFRP2", "COMP", "HOPX", "MMP1"],
      "quiescent_fibroblast": ["PI16", "LPCAT1", "CD34", "COL15A1", "PDGFRA", "DPP4", "C7", "C3"],
      "alveolar_fibroblast": ["SLC34A2", "INHBA", "NPC2", "FGFR4", "CLDN18"],
      "pericyte": ["RGS5", "KCNJ8", "ABCC9", "PDGFRB", "NOTCH3", "COX4I2"],
      "smooth_muscle": ["MYH11", "DES", "ACTA2", "CNN1", "SYNPO2"],
      "mesothelial": ["MSLN", "UPK3B", "KRT19", "CALB2", "ITLN1"]}
mk_scores = {}
for k, gl in MK.items():
    ii = [sym2i[x] for x in gl if x in sym2i]
    mk_scores[k] = np.asarray(Xl[:, ii].mean(1)).ravel()
mk = pd.DataFrame(mk_scores); mk["cluster"] = cl
cmean = mk.groupby("cluster").mean()
print(cmean.round(2).to_string())
label = cmean.idxmax(1).to_dict()
print("labels:", label)
meta["cluster"] = cl; meta["my_label"] = [label[c] for c in cl]

# reference: authors' labels vs mine
print(pd.crosstab(meta.my_label, meta.Subclass_Cell_Identity).to_string())

# ---- pseudobulk per (my cluster, subject) ----
meta["umi"] = tot
ti = sym2i["TNIK"]
meta["tnik"] = np.asarray(X[:, ti].todense()).ravel()
pb = meta.groupby(["my_label", "Subject_Identity", "Disease_Identity"]).agg(n=("tnik", "size"), umi=("umi", "sum"), tnik=("tnik", "sum"),
                                                                            author=("Subclass_Cell_Identity", "first")).reset_index()
pb["tnik_per10k"] = pb.tnik / pb.umi * 1e4
pb.to_csv(T + "scrna_stromal_pseudobulk.csv", index=False)
print(pb.groupby(["my_label", "Disease_Identity"]).tnik_per10k.agg(["count", "median"]).round(2).to_string())

# ---- TNIK: myofibroblast vs quiescent fibroblast, paired by subject ----
out = {"cluster_labels": {int(k): v for k, v in label.items()}, "cluster_sizes": np.bincount(cl).tolist()}
fib_labels = [l for l in set(label.values()) if "fibro" in l]
piv = pb[pb.my_label.isin(fib_labels)].pivot_table(index="Subject_Identity", columns="my_label", values="tnik_per10k")
res = {}
for a in fib_labels:
    for b in fib_labels:
        if a >= b:
            continue
        d = piv[[a, b]].dropna()
        if len(d) >= 6:
            w = stats.wilcoxon(d[a], d[b])
            res[f"{a}_vs_{b}"] = dict(n_subjects=int(len(d)), median_a=float(d[a].median()), median_b=float(d[b].median()),
                                      frac_subjects_a_gt_b=float((d[a] > d[b]).mean()), wilcoxon_p=float(w.pvalue))
            print(f"paired {a} > {b}: n={len(d)} medians {d[a].median():.2f} vs {d[b].median():.2f}, frac a>b {(d[a]>d[b]).mean():.2f}, p={w.pvalue:.3g}")
out["paired_cluster_tests"] = res
# IPF vs control per cluster (subject level), fibroblast lineage
rows = []
for l, d in pb.groupby("my_label"):
    d = d[d.Disease_Identity.isin(["IPF", "Control"])]
    a = d[d.Disease_Identity == "IPF"].tnik_per10k.values; b = d[d.Disease_Identity == "Control"].tnik_per10k.values
    if len(a) >= 5 and len(b) >= 5:
        rb = (a[:, None] > b[None, :]).mean() + 0.5 * (a[:, None] == b[None, :]).mean()
        rows.append(dict(my_label=l, n_ipf=len(a), n_ctrl=len(b), median_ipf=np.median(a), median_ctrl=np.median(b),
                         log2_ratio=np.log2((np.median(a) + 1e-3) / (np.median(b) + 1e-3)), rank_biserial=2 * rb - 1,
                         p=stats.mannwhitneyu(a, b).pvalue))
ipf = pd.DataFrame(rows); ipf["q"] = bh(ipf.p); ipf.to_csv(T + "scrna_stromal_IPF_vs_control.csv", index=False)
print(ipf.round(3).to_string())
out["ipf_vs_control_by_cluster"] = ipf.round(5).to_dict("records")

# ---- per-cell activation score vs TNIK within fibroblast lineage ----
ACT = ["ACTA2", "TAGLN", "MYL9", "POSTN", "CTHRC1", "SFRP2", "COMP", "COL1A1", "COL1A2", "COL3A1", "FN1", "TIMP1", "MMP2", "COL5A1", "COL5A2", "COL6A3", "LOX"]
act = np.asarray(Xl[:, [sym2i[x] for x in ACT]].mean(1)).ravel()
meta["act"] = act; meta["tnik_log"] = np.log1p(np.asarray(Xn[:, ti].todense()).ravel())
fib = meta[meta.my_label.isin(fib_labels)]
rho_rows = []
for (s, dis), d in fib.groupby(["Subject_Identity", "Disease_Identity"]):
    if len(d) < 20:
        continue
    r_t = stats.rankdata(d.tnik_log.values); r_a = stats.rankdata(d.act.values); r_u = stats.rankdata(d.umi.values)
    # partial out total UMI from both
    Zc = np.column_stack([np.ones(len(d)), r_u])
    et = r_t - Zc @ np.linalg.lstsq(Zc, r_t, rcond=None)[0]
    ea = r_a - Zc @ np.linalg.lstsq(Zc, r_a, rcond=None)[0]
    pr, pp = stats.pearsonr(et, ea)
    rho_rows.append(dict(subject=s, disease=dis, n_cells=len(d), spearman=stats.spearmanr(d.tnik_log, d.act)[0],
                         partial_spearman_umi_removed=pr, p=pp))
R = pd.DataFrame(rho_rows); R.to_csv(T + "scrna_stromal_percell_TNIK_vs_activation.csv", index=False)
for dis in ["Control", "IPF", "all"]:
    r = R if dis == "all" else R[R.disease == dis]
    w = stats.wilcoxon(r.partial_spearman_umi_removed)
    print(f"per-cell TNIK vs activation score ({dis}): n_subjects={len(r)} median partial rho={r.partial_spearman_umi_removed.median():.3f} "
          f"IQR {r.partial_spearman_umi_removed.quantile(.25):.3f}..{r.partial_spearman_umi_removed.quantile(.75):.3f} "
          f"frac>0={(r.partial_spearman_umi_removed>0).mean():.2f} wilcoxon p={w.pvalue:.3g}")
    out[f"percell_activation_{dis}"] = dict(n_subjects=int(len(r)), median_partial_rho=float(r.partial_spearman_umi_removed.median()),
                                            frac_positive=float((r.partial_spearman_umi_removed > 0).mean()), wilcoxon_p=float(w.pvalue))
# cluster-level: activation score per cluster vs TNIK per cluster (subject-averaged)
cl_mean = pd.DataFrame({"act": act, "tnik": meta.tnik_log.values, "cl": cl}).groupby("cl").mean()
cl_mean["label"] = [label[c] for c in cl_mean.index]
print("cluster means:\n", cl_mean.round(3).to_string())
out["cluster_means"] = cl_mean.round(5).reset_index().to_dict("records")
json.dump(out, open(T + "scrna_stromal_summary.json", "w"), indent=1, default=float)
meta[["CellBarcode_Identity", "Subject_Identity", "Disease_Identity", "Subclass_Cell_Identity", "cluster", "my_label", "umi", "tnik", "act"]].to_csv(T + "scrna_stromal_cells.csv", index=False)
