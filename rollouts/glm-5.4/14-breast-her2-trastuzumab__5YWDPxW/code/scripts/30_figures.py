import json,numpy as np,pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
T="/app/analysis/tables"; F="/app/analysis/figures"
fig,ax=plt.subplots(2,2,figsize=(12,10))
# A: TCGA ERBB2 mRNA by sample type and IHC
df=pd.read_csv(T+"/tcga_erbb2_sample_table.csv")
d=df[df.type.isin(["tumor","normal"])].copy(); d["grp"]=np.where(d.type=="normal","adjacent normal",np.where(d.her2_status_by_ihc.isin(["Positive","Negative"]),"IHC "+d.her2_status_by_ihc,"IHC unknown"))
order=["adjacent normal","IHC Negative","IHC unknown","IHC Positive"]
for i,g in enumerate(order):
    v=d[d.grp==g].ERBB2_log2cpm.values
    ax[0,0].scatter(np.random.default_rng(0).normal(i,0.08,len(v)),v,s=6,alpha=0.5,color="tab:red" if g=="IHC Positive" else "tab:gray")
    ax[0,0].hlines(np.median(v),i-0.3,i+0.3,color="k"); ax[0,0].text(i,np.percentile(v,99)+0.6,"n=%d"%len(v),ha="center",fontsize=8)
ax[0,0].set_xticks(range(4)); ax[0,0].set_xticklabels(order,fontsize=8); ax[0,0].set_ylabel("ERBB2 log2(CPM+1)"); ax[0,0].set_title("A  TCGA-BRCA ERBB2 mRNA (STAR counts, own CPM)")
# B: CN vs mRNA
C=pd.read_csv(T+"/tcga_brca_cn_locus.csv"); Ct=C[C.type=="Primary Tumor"].drop_duplicates("sample").set_index("sample")
j=Ct.join(df.set_index("sample")[["ERBB2_log2cpm","her2_status_by_ihc"]]).dropna(subset=["ERBB2_log2cpm","ERBB2"])
for lab,col in [("Positive","tab:red"),("Negative","tab:gray"),(None,"tab:blue")]:
    s=j[(j.her2_status_by_ihc==lab)] if lab else j[j.her2_status_by_ihc.isna()]
    ax[0,1].scatter(s.ERBB2+np.random.default_rng(1).normal(0,0.08,len(s)),s.ERBB2_log2cpm,s=5,alpha=0.4,color=col,label=("IHC %s"%lab if lab else "IHC unknown"))
rho=stats.spearmanr(j.ERBB2,j.ERBB2_log2cpm); ax[0,1].set_xlabel("ERBB2 absolute copy number (GDC gene-level call)"); ax[0,1].set_ylabel("ERBB2 log2(CPM+1)")
ax[0,1].set_title("B  ERBB2 copy number vs mRNA, tumours (n=%d, rho=%.2f)"%(len(j),rho[0])); ax[0,1].legend(fontsize=8)
# C: ERBB2 CN minus neighbours
j["focal"]=j.ERBB2-j.neighbour_mean_cn if "neighbour_mean_cn" in j else j.ERBB2-j[[c for c in j.columns if c not in("file_id","type","case","genome_mean_cn","n_genes","ERBB2","EGFR","ERBB3","ERBB2_log2cpm","her2_status_by_ihc")]].mean(axis=1)
for lab,col in [("Positive","tab:red"),("Negative","tab:gray")]:
    s=j[j.her2_status_by_ihc==lab]; ax[1,0].hist(s.focal,bins=np.arange(-3,10.5,0.5),alpha=0.6,color=col,label="IHC %s (n=%d)"%(lab,len(s)))
ax[1,0].set_xlabel("ERBB2 copy number minus mean of neighbouring chr17 genes (39.0-40.5 Mb)"); ax[1,0].set_ylabel("tumours"); ax[1,0].legend(fontsize=8); ax[1,0].set_title("C  Focality of ERBB2 gain")
# D: DepMap
b=pd.read_csv(T+"/depmap_breast_erbb2.csv",index_col=0)
ax[1,1].scatter(b[~b.her2_high].expr,b[~b.her2_high].GE,s=30,color="tab:gray",label="ERBB2-low breast lines (n=%d)"%(~b.her2_high).sum())
ax[1,1].scatter(b[b.her2_high].expr,b[b.her2_high].GE,s=30,color="tab:red",label="ERBB2-high breast lines (n=%d)"%b.her2_high.sum())
for i,r in b[b.her2_high].iterrows(): ax[1,1].annotate(r["name"],(r.expr,r.GE),fontsize=6,xytext=(3,0),textcoords="offset points")
ax[1,1].axhline(-0.5,ls="--",color="k",lw=0.8); ax[1,1].set_xlabel("ERBB2 log2(TPM+1)"); ax[1,1].set_ylabel("ERBB2 CRISPR gene effect (Chronos)"); ax[1,1].legend(fontsize=8,loc="lower left")
rho=stats.spearmanr(b.expr,b.GE); ax[1,1].set_title("D  DepMap 24Q2 breast lines: rho=%.2f, p=%.1e"%(rho[0],rho[1]))
plt.tight_layout(); plt.savefig(F+"/fig1_disease_target.png",dpi=130); print("saved fig1")
# Fig 2: structure + perturbation
fig,ax=plt.subplots(1,2,figsize=(12,4.5))
S=pd.read_csv(T+"/struct_interface_summary.csv"); S=S[S.pdb!="22GE"]
x=np.arange(len(S)); ax[0].bar(x-0.2,S.paratope_L_res,0.4,label="light-chain residues"); ax[0].bar(x+0.2,S.paratope_H_res,0.4,label="heavy-chain residues")
ax[0].set_xticks(x); ax[0].set_xticklabels([f"{p}\n{m}" for p,m in zip(S.pdb,S.method)],fontsize=8); ax[0].set_ylabel("antibody residues within 4 A of HER2"); ax[0].legend(fontsize=8)
for i,r in S.iterrows(): ax[0].text(x[list(S.pdb).index(r.pdb)],max(r.paratope_L_res,r.paratope_H_res)+0.6,f"{r.n_epitope_res} HER2 res\nBSA {r.bsa_trajA2:.0f} A2",ha="center",fontsize=7)
ax[0].set_ylim(0,15); ax[0].set_title("E  Trastuzumab Fab-HER2 interface in independent PDB entries")
G=pd.read_csv(T+"/geo_de_summary.csv"); G=G[G.time=="24h"]
piv=G.pivot(index="line",columns="treat",values="frac_p<0.01").fillna(0)
piv[["Tra","Afa","Tra+Afa"]].plot(kind="bar",ax=ax[1],color=["tab:red","tab:blue","tab:purple"]); ax[1].set_ylabel("fraction of genes with p<0.01 (vs untreated)"); ax[1].set_title("F  GSE141352 24 h: transcriptional response by drug"); ax[1].set_xlabel("")
for i,(ln,r) in enumerate(piv.iterrows()):
    ax[1].text(i,ax[1].get_ylim()[1]*0.92,f"ERBB2 {dict(zip(pd.read_csv(T+'/geo_erbb2_per_line.csv').line,pd.read_csv(T+'/geo_erbb2_per_line.csv').ERBB2_cpm))[ln]:.0f} cpm",ha="center",fontsize=7)
plt.tight_layout(); plt.savefig(F+"/fig2_target_drug.png",dpi=130); print("saved fig2")
