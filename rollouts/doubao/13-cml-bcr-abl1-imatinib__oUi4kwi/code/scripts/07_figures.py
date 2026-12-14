import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
D="/app/analysis/data"; O="/app/analysis/output/figs"
plt.rcParams.update({"font.size":10,"figure.dpi":130})

# ---- Fig 1: DFG geometry ----
structs=["1IEP","2HYY","3K5V","2GQG"]; labels=["1IEP\nimatinib","2HYY\nimatinib","3K5V\nimatinib+GNF2","2GQG\ndasatinib (active)"]
phe_glu=[10.49,10.55,10.58,5.24]; asp_lys=[7.54,7.40,7.47,5.56]
x=np.arange(4); w=0.38
fig,ax=plt.subplots(figsize=(7,4))
b1=ax.bar(x-w/2,phe_glu,w,label="DFG-Phe Cα — αC Glu Cα (Å)",color="#c0392b")
b2=ax.bar(x+w/2,asp_lys,w,label="DFG-Asp OD — Lys NZ (Å)",color="#2c3e50")
ax.bar_label(b1,fmt="%.1f"); ax.bar_label(b2,fmt="%.1f")
ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylabel("distance (Å)")
ax.set_title("ABL1 DFG motif geometry (computed from PDB coordinates)")
ax.legend(); fig.tight_layout(); fig.savefig(f"{O}/fig1_dfg_geometry.png"); plt.close(fig)

# ---- Fig 2: Klaeger dose-response with my 4PL ----
kl=pd.read_csv(f"{D}/klaeger/Imatinib_supplement_final.csv")
doses=np.array([3,10,30,100,300,1000,3000,30000],float)
cols=[f"Relative Intensity {d} nM" for d in doses.astype(int)]
def f4(x,b,t,le,h): return b+(t-b)/(1+np.exp(h*(np.log(x)-le)))
fig,ax=plt.subplots(figsize=(7,4.5))
for gene,c in [("ABL1","#c0392b"),("ABL2","#e67e22"),("DDR1","#8e44ad"),("SRC","#27ae60"),("EGFR","#2980b9")]:
    r=kl[kl["Gene Name"]==gene].iloc[0]
    y=r[cols].values.astype(float); y[y==0]=np.nan
    m=~np.isnan(y)
    popt,_=curve_fit(f4,doses[m],y[m],p0=[0,1,np.log(200),-1],maxfev=100000,
                     bounds=([-0.5,0.2,np.log(1),-4],[1.5,2.5,np.log(1e5),0.05]))
    xx=np.logspace(np.log10(3),np.log10(3e4),200)
    ax.plot(xx,f4(xx,*popt),c=c,lw=1.6)
    ax.scatter(doses[m],y[m],c=c,s=28,label=f"{gene} (EC50 {np.exp(popt[2]):.0f} nM)")
ax.axhline(0.5,ls="--",c="grey",lw=0.8); ax.set_xscale("log")
ax.set_xlabel("imatinib concentration (nM)"); ax.set_ylabel("relative kinobead capture (DMSO=1)")
ax.set_title("Imatinib competition curves, re-fit from raw LFQ (PRIDE PXD005336)"); ax.legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/fig2_klaeger_curves.png"); plt.close(fig)

# ---- Fig 3: Davis selectivity ----
dv=pd.read_csv("/app/analysis/output/davis_imatinib_kd.csv",index_col=0)["Kd_nM"]
meas=dv[dv<10000]
fig,ax=plt.subplots(figsize=(7,4))
ax.hist(np.log10(meas),bins=30,color="#34495e",edgecolor="white")
ax.axvline(np.log10(dv["ABL1"]),c="#c0392b",lw=2,label=f"ABL1 WT Kd={dv['ABL1']:.0f} nM")
ax.axvline(np.log10(dv["ABL1(T315I)"]),c="#e67e22",lw=2,ls="--",label="ABL1 T315I: ≥10,000 nM (censored)")
ax.set_xlabel("log10 imatinib Kd (nM), Davis panel"); ax.set_ylabel("number of kinase targets")
ax.set_title(f"Imatinib binding selectivity: {len(meas)}/442 targets quantified below 10 µM")
ax.legend(); fig.tight_layout(); fig.savefig(f"{O}/fig3_davis_selectivity.png"); plt.close(fig)

# ---- Fig 4: CRISPR dependency ----
ge=pd.read_csv(f"{D}/depmap/CRISPRGeneEffect_full.csv",index_col=0).T
ge.index=[g.split(" (")[0] for g in ge.index]
fused=set(pd.read_csv(f"{D}/depmap/OmicsFusionFiltered.csv").query("FusionName in ['BCR--ABL1','ABL1--BCR']").ModelID)
fig,axes=plt.subplots(1,2,figsize=(8,4),sharey=True)
for ax,g in zip(axes,["ABL1","BCR"]):
    r=ge.loc[g].dropna(); f=r[r.index.isin(fused)]; nf=r[~r.index.isin(fused)]
    bp=ax.boxplot([nf,f],labels=[f"non-fused\nn={len(nf)}",f"BCR-ABL1+\nn={len(f)}"],
                  patch_artist=True,medianprops=dict(color="black"))
    for patch,c in zip(bp["boxes"],["#bdc3c7","#c0392b"]): patch.set_facecolor(c)
    ax.scatter(np.full(len(f),2)+np.random.uniform(-0.08,0.08,len(f)),f,color="black",s=18,zorder=3)
    ax.set_title(f"{g} Chronos gene effect"); ax.axhline(-1,ls="--",c="grey",lw=0.8)
axes[0].set_ylabel("gene effect (more negative = essential)")
fig.suptitle("Fusion-selective CRISPR dependency, DepMap 24Q2 (Cliff's delta = -1.00)")
fig.tight_layout(); fig.savefig(f"{O}/fig4_crispr_dependency.png"); plt.close(fig)

# ---- Fig 5: PRISM ----
pr=pd.read_csv("/app/analysis/output/prism_imatinib_perline.csv",index_col=0)
fig,ax=plt.subplots(figsize=(7,4))
nf=pr[~pr.fused].lfc; f=pr[pr.fused].lfc
ax.hist(nf,bins=60,color="#bdc3c7",label=f"non-fused (n={len(nf)})")
ax.hist(f,bins=20,color="#c0392b",label=f"BCR-ABL1+ (n={len(f)})")
ax.axvline(nf.median(),c="grey",ls="--"); ax.axvline(f.median(),c="#c0392b",ls="--")
ax.set_xlabel("imatinib viability log2 fold change (2.5 µM, 5 d)"); ax.set_ylabel("cell lines")
ax.set_title("PRISM 24Q2: imatinib selectively kills fused lines (rank 1 of 1518 drugs, p=3.2e-8)")
ax.legend(); fig.tight_layout(); fig.savefig(f"{O}/fig5_prism.png"); plt.close(fig)
print("figures written")
