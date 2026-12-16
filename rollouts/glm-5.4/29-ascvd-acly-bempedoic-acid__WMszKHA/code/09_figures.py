import pandas as pd, numpy as np, json, gzip, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "figure.dpi": 150})
# Fig 1: GTEx median TPM across tissues for ACLY, SLC27A3, HMGCR, LDLR (sorted by ACLY)
e = pd.read_csv("/app/data/raw/gtex_v8_gene_median_tpm.gct.gz", sep="\t", skiprows=2).set_index("Description")
e = e.drop(columns=["Name"]); e.index = e.index.str.upper()
tissues = [c for c in e.columns]
genes = ["ACLY", "SLC27A3", "SLC27A2", "HMGCR", "LDLR"]
fig, axes = plt.subplots(1, 5, figsize=(12, 3.2), sharey=True)
order = e.loc["ACLY"].sort_values(ascending=False).index
for ax, g in zip(axes, genes):
    v = e.loc[g, order]; cols = ["#c0392b" if t in ("Liver",) else ("#2980b9" if t.startswith("Artery") else ("#7f8c8d" if t == "Muscle - Skeletal" else "#bdc3c7")) for t in order]
    ax.bar(range(len(v)), v.values, color=cols); ax.set_yscale("symlog", linthresh=1); ax.set_title(g); ax.set_xticks([])
    if ax is axes[0]: ax.set_ylabel("median TPM (symlog)")
    for t, c in [("Liver", "#c0392b"), ("Artery - Aorta", "#2980b9"), ("Muscle - Skeletal", "#7f8c8d")]:
        i = list(order).index(t); ax.text(i, max(v.values) * 1.3, {"Liver": "L", "Artery - Aorta": "Ao", "Muscle - Skeletal": "Mu"}[t], ha="center", fontsize=7, color=c)
axes[-1].legend(handles=[plt.Rectangle((0, 0), 1, 1, color=c) for c in ["#c0392b", "#2980b9", "#7f8c8d", "#bdc3c7"]], labels=["liver", "artery", "skeletal muscle", "other tissues"], fontsize=6, loc="upper right")
fig.suptitle("GTEx v8 median TPM by tissue (54 tissues, ordered by ACLY)"); fig.tight_layout(); fig.savefig("/app/analysis/figures/fig1_gtex_tissue_expression.png"); fig.savefig("/app/proof/fig1_gtex_tissue_expression.png")
# Fig 2: LDL-C regional association at ACLY + ACLY eQTL (Artery_Tibial) 
k = pd.read_csv("/app/analysis/tables/gwas_kanai_chr17_window.csv"); D = pd.read_csv("/app/analysis/tables/ACLY_eqtl_vs_LDL_all_pairs.csv")
fig, axes = plt.subplots(2, 1, figsize=(9, 4.5), sharex=True)
ax = axes[0]; ax.scatter(k.pos38 / 1e6, -np.log10(k.p), s=3, c="#7f8c8d"); ax.axhline(-np.log10(5e-8), ls="--", c="r", lw=0.6, label="5e-8")
ax.set_ylabel("-log10 p (LDL-C, GCST90018961)"); ax.legend(fontsize=6); ax.set_title("LDL-cholesterol GWAS at the ACLY locus (GRCh38 chr17); red line = 5e-8")
ax.axvspan(41.866916, 41.930551, color="orange", alpha=0.3)
ax = axes[1]; sub = D[D.tissue == "Artery_Tibial"]; ax.scatter(sub.pos38 / 1e6, -np.log10(sub.eqtl_p), s=4, c="#2980b9", label="ACLY cis-eQTL, GTEx Artery_Tibial (significant pairs)")
sub2 = D[D.tissue == "Thyroid"]; ax.scatter(sub2.pos38 / 1e6, -np.log10(sub2.eqtl_p), s=4, c="#27ae60", label="Thyroid")
ax.set_ylabel("-log10 p (eQTL)"); ax.set_xlabel("chr17 position (Mb)"); ax.legend(fontsize=6); ax.axvspan(41.866916, 41.930551, color="orange", alpha=0.3); ax.set_xlim(41.2, 42.7)
fig.tight_layout(); fig.savefig("/app/proof/fig2_aclay_locus_gwas_eqtl.png"); fig.savefig("/app/analysis/figures/fig2_aclay_locus_gwas_eqtl.png")
# Fig 3: plaque vs control (GSE100927)
import gzip
rows = []; meta = {"tissue": []}
with gzip.open("/app/data/raw/GSE100927_series_matrix.txt.gz", "rt") as fh:
    for line in fh:
        if line.startswith("!Sample_characteristics_ch1"):
            v = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if v[0].startswith("tissue"): meta["tissue"] = v
        if line.startswith('"A_33_P3415042"') or line.startswith('"A_23_P15394"') or line.startswith('"A_24_P179816"'):
            p = line.rstrip("\n").split("\t"); rows.append((p[0].strip('"'), [float(x) for x in p[1:]]))
tissue = np.array(meta["tissue"]); grp = np.where(np.char.startswith(tissue, "Atherosclerotic"), "atherosclerotic", "control")
fig, axes = plt.subplots(1, 3, figsize=(8, 3))
for ax, (probe, name) in zip(axes, [("A_33_P3415042", "ACLY"), ("A_24_P179816", "SLC27A3 (ACSVL3)"), ("A_23_P15394", "CD68 (macrophage control)")]):
    vals = np.array(dict(rows)[probe]); 
    ax.boxplot([vals[grp == "control"], vals[grp == "atherosclerotic"]], tick_labels=["control artery", "plaque"], widths=0.6); ax.set_title(f"{name} ({probe})", fontsize=8); ax.set_ylabel("log2 signal")
fig.suptitle("GSE100927: peripheral artery plaque vs control (n=69 vs 35)"); fig.tight_layout(); fig.savefig("/app/proof/fig3_plaque_expression.png"); fig.savefig("/app/analysis/figures/fig3_plaque_expression.png")
print("figures written")
