import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
OUT="/app/analysis/tables/"; FIG="/app/analysis/figures/"

# ---- Figure 1: GLS vs Braak in four cohorts ----
fig, axes = plt.subplots(1,4, figsize=(16,3.6))
d13=pd.read_csv(OUT+"GSE131617_modules.csv", index_col=0)
lab={0:"0",1:"I-II",2:"III-IV",3:"V-VI"}
d13["lab"]=d13["braak"].map(lab)
order=["0","I-II","III-IV","V-VI"]
axes[0].boxplot([d13[d13.lab==o].GLS.values for o in order], labels=order)
axes[0].set_title(f"GSE131617 (n=213)\nSpearman r=-0.075, p=0.28")
axes[0].set_xlabel("Braak NFT stage"); axes[0].set_ylabel("GLS (log2)")

d48=pd.read_csv(OUT+"GSE48350_modules.csv", index_col=0).dropna(subset=["braak"])
axes[1].boxplot([d48[d48.braak==b].GLS.values for b in sorted(d48.braak.unique())],
                labels=[str(b) for b in sorted(d48.braak.unique())])
axes[1].set_title(f"GSE48350 (n=77)\nSpearman r=+0.104, p=0.37")
axes[1].set_xlabel("Braak stage")

d10=pd.read_csv(OUT+"GSE106241_modules.csv", index_col=0)
axes[2].boxplot([d10[d10.braak==b].GLS.values for b in sorted(d10.braak.unique())],
                labels=[str(int(b)) for b in sorted(d10.braak.unique())])
axes[2].set_title(f"GSE106241 (n=60)\nSpearman r=-0.289, p=0.025")
axes[2].set_xlabel("Braak stage")

d29=pd.read_csv(OUT+"GSE29652_modules.csv", index_col=0)
lab2={1:"I-II",2:"III-IV",3:"V-VI"}
d29["lab"]=d29["braak"].map(lab2)
axes[3].boxplot([d29[d29.lab==o].GLS.values for o in ["I-II","III-IV","V-VI"]], labels=["I-II","III-IV","V-VI"])
axes[3].set_title(f"GSE29652 LCM astrocytes (n=18)\nSpearman r=-0.262, p=0.29")
axes[3].set_xlabel("Braak stage")
for a in axes: a.grid(alpha=.3)
plt.tight_layout(); plt.savefig(FIG+"fig1_GLS_vs_Braak.png", dpi=140); plt.close()

# ---- Figure 2: GLS vs astrocyte reactivity / excitotoxicity (GSE131617) ----
fig, axes = plt.subplots(1,3, figsize=(13,3.8))
for ax,col,ttl in zip(axes,["reactivity","excitotoxicity","neuronal"],
                      ["astrocyte reactivity module","neuronal excitotoxicity module","neuronal marker module"]):
    r,p=stats.spearmanr(d13[col], d13.GLS)
    ax.scatter(d13[col], d13.GLS, s=8, alpha=.5)
    ax.set_xlabel(ttl+" (z-score mean)"); ax.set_ylabel("GLS (log2)")
    ax.set_title(f"rho={r:.2f}, p={p:.1e}"); ax.grid(alpha=.3)
plt.tight_layout(); plt.savefig(FIG+"fig2_GLS_modules_GSE131617.png", dpi=140); plt.close()

# ---- Figure 3: crizotinib effects on GLS + the 10 uM artefact ----
import json
fig, axes = plt.subplots(1,2, figsize=(11,4))
vals=[0.7118, 0.1484, 0.2064, 0.4198, -0.0039]
labs=["ReNcell VM\n1 uM (n=3)","GSC 559\n(n=2)","GSC 827\n(n=2)","GSC 1005\n(n=2)","GBM14\n(n=2)"]
cols=["tab:blue","tab:blue","tab:blue","tab:blue","tab:blue"]
axes[0].bar(range(len(vals)), vals, color=cols)
axes[0].axhline(0, color="k", lw=.8)
axes[0].set_xticks(range(len(vals))); axes[0].set_xticklabels(labs, fontsize=8)
axes[0].set_ylabel("GLS log2FC (crizotinib - control)")
axes[0].set_title("Crizotinib does not lower GLS mRNA in human neural/glial cells")
axes[0].grid(alpha=.3, axis="y")

lib=pd.read_csv(OUT+"GSE164788_library_vs_global_shift.csv")
axes[1].scatter(lib.libsize_ratio_log2, lib.global_median_lfc, s=14, alpha=.6, label="other drugs")
cri=lib[lib.drug=="crizotinib"]
axes[1].scatter(cri.libsize_ratio_log2, cri.global_median_lfc, s=90, color="red", label="crizotinib")
for _,r in cri.iterrows():
    axes[1].annotate(f"{r.conc:g} uM", (r.libsize_ratio_log2, r.global_median_lfc), fontsize=8)
axes[1].set_xlabel("log2(library size / matched DMSO)"); axes[1].set_ylabel("global median log2FC")
axes[1].set_title("Low-depth samples create a global 'down-regulation' artefact\n(Spearman rho=0.78, p=2e-45)")
axes[1].legend(); axes[1].grid(alpha=.3)
plt.tight_layout(); plt.savefig(FIG+"fig3_crizotinib_GLS_and_artefact.png", dpi=140); plt.close()
print("figures written")
