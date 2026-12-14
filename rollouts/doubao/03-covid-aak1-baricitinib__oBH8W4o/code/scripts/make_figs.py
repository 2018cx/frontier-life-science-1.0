import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Fig 1: AAK1 DE across GSE147507 replicated contrasts
k=pd.read_csv("results/gse147507_keygenes.tsv",sep="\t")
a=k[k.gene=="AAK1"].copy()
a=a[a.contrast.str.startswith(("S1_","S2_","S5_","S6_","S7_","S16_"))]
order=["S1_NHBE","S2_A549","S5_A549","S6_A549ACE2","S7_Calu3","S16_A549ACE2"]
a["contrast"]=pd.Categorical(a.contrast,order,ordered=True); a=a.sort_values("contrast")
fig,ax=plt.subplots(figsize=(8,4.2))
colors=["#c0392b" if v>0 else "#2471a3" for v in a.log2FC]
ax.bar(range(len(a)),a.log2FC,color=colors,alpha=.8)
for i,(_,r) in enumerate(a.iterrows()):
    sig="FDR<0.05" if float(r.FDR)<0.05 else f"FDR={r.FDR}"
    ax.text(i,r.log2FC+(0.04 if r.log2FC>0 else -0.04),sig,ha="center",
            va="bottom" if r.log2FC>0 else "top",fontsize=8)
ax.axhline(0,color="k",lw=.8); ax.set_xticks(range(len(a)))
ax.set_xticklabels([c.replace("_","\n") for c in order],fontsize=8)
ax.set_ylabel("log2 fold change (SARS-CoV-2 vs mock)")
ax.set_title("AAK1 mRNA response to SARS-CoV-2 (GSE147507, raw counts reanalyzed)")
plt.tight_layout(); plt.savefig("figures/fig1_aak1_de.png",dpi=140); plt.close()

# Fig 2: CRISPR z-scores across 12 screens for AAK1 and controls
c=pd.read_csv("results/crispr_meta_lookup.tsv",sep="\t")
piv=c.pivot(index="screen",columns="gene",values="z")
genes=["AAK1","BMP2K","GAK","STK16","ACE2","CTSL","NPC1","VPS35","SNX27"]
piv=piv[genes].sort_index()
fig,ax=plt.subplots(figsize=(9,5.5))
im=ax.imshow(piv.values,aspect="auto",cmap="RdBu_r",vmin=-6,vmax=12)
ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes,fontsize=9)
ax.set_yticks(range(len(piv.index))); ax.set_yticklabels(piv.index,fontsize=8)
for i in range(piv.shape[0]):
    for j in range(piv.shape[1]):
        v=piv.values[i,j]
        if not np.isnan(v): ax.text(j,i,f"{v:.1f}",ha="center",va="center",fontsize=7,
              color="white" if abs(v)>5 else "black")
ax.set_title("Residual z-scores in 12 genome-wide SARS-CoV-2 CRISPR screens (GSE175666)\nKO: positive = proviral dependency; Act: negative = restriction on activation")
fig.colorbar(im,ax=ax,label="residual z-score",shrink=.7)
plt.tight_layout(); plt.savefig("figures/fig2_crispr_z.png",dpi=140); plt.close()
print("figures written")

# Fig 3: docking affinity matrix
import json
sm=pd.read_csv("results/score_matrix.tsv",sep="\t").set_index("receptor")
order=["4WSQ","5L4Q","5TE0","8GMC","8GMD","9QB5","4W9X","6VN8"]
sm=sm.loc[order,["native","baricitinib","baricitinib_pubchem","dexamethasone"]]
fig,ax=plt.subplots(figsize=(9,4.6))
x=np.arange(len(order)); w=0.2
cols=["#1b4f72","#c0392b","#e59866","#7d8ca3"]
for k,c in enumerate(sm.columns):
    ax.bar(x+(k-1.5)*w, sm[c].values, w, label=c.replace("_"," "), color=cols[k])
ax.set_xticks(x); ax.set_xticklabels([f"{o}\n({'BIKE' if o=='4W9X' else 'JAK2' if o=='6VN8' else 'AAK1'})" for o in order],fontsize=8)
ax.set_ylabel("Vina affinity (kcal/mol)"); ax.axhline(0,color="k",lw=.6)
ax.set_title("Docking: native ligands, baricitinib, dexamethasone (mean of 3 seeds)")
ax.legend(fontsize=8); plt.tight_layout()
plt.savefig("figures/fig3_docking_scores.png",dpi=140); plt.close()

# Fig 4: redock top1 vs best-mode RMSD
re=pd.read_csv("results/redock_ensemble_rmsd.tsv",sep="\t")
g=re.groupby("receptor").agg(top1=("top1_RMSD","mean"),best=("best_mode_RMSD","min")).loc[order]
fig,ax=plt.subplots(figsize=(9,4))
ax.bar(x-0.2,g.top1,0.4,label="top-1 pose RMSD",color="#2471a3")
ax.bar(x+0.2,g.best,0.4,label="best-of-10-modes RMSD",color="#48c9b0")
ax.axhline(2,color="red",ls="--",lw=1,label="2 A threshold")
ax.set_xticks(x); ax.set_xticklabels(order); ax.set_ylabel("RMSD vs crystal pose (A)")
ax.set_title("Redocking controls: pose recovery in the experimental pocket")
ax.legend(); plt.tight_layout(); plt.savefig("figures/fig4_redock_rmsd.png",dpi=140); plt.close()
print("figs 3-4 written")
