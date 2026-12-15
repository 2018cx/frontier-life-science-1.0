import pandas as pd, numpy as np, re, json, warnings
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from Bio.PDB import FastMMCIFParser
warnings.filterwarnings("ignore")
plt.rcParams.update({"font.size":10,"figure.dpi":130})
# ---------- Fig 1: ClinVar architecture ----------
df=pd.read_csv("/app/data/clinvar/MYH7_parsed.csv")
def simp(c):
    c=str(c).lower()
    if c.startswith("pathogenic"): return "Pathogenic"
    if c.startswith("likely pathogenic"): return "Likely pathogenic"
    if "uncertain" in c: return "VUS"
    if c.startswith("likely benign"): return "Likely benign"
    if c.startswith("benign"): return "Benign"
    if "conflicting" in c: return "Conflicting"
    return "Other/none"
df["cls"]=df.classification.map(simp)
order=["Pathogenic","Likely pathogenic","VUS","Conflicting","Likely benign","Benign","Other/none"]
counts=df.cls.value_counts().reindex(order).fillna(0)
def tg(t):
    t=str(t).lower()
    if "hypertrophic" in t: return "HCM"
    if "dilated" in t: return "DCM"
    if "noncompaction" in t: return "LVNC"
    if "storage" in t: return "Myosin storage"
    return "other/unspecified"
df["trait"]=df.traits.map(tg)
df["res"]=df.protein_change.map(lambda pc:(lambda m:int(m.group(1)) if m else np.nan)(re.search(r"[A-Za-z*]?(\d+)",str(pc))))
def dom(r):
    if pd.isna(r): return "unknown"
    if r<85: return "N-term/SH3 (1-84)"
    if r<=778: return "motor (85-778)"
    if r<=935: return "converter/lever (779-935)"
    return "tail (936-1935)"
plp=df[df.cls.isin(["Pathogenic","Likely pathogenic"])]
hcm=plp[plp.trait=="HCM"]
mis=df[df.consequence.fillna("").str.contains("missense")]
fig,ax=plt.subplots(1,3,figsize=(15,4.2))
colors=["#c0392b","#e67e22","#7f8c8d","#f1c40f","#7fb3d5","#2874a6","#bdc3c7"]
ax[0].bar(range(len(counts)),counts.values,color=colors); ax[0].set_xticks(range(len(counts))); ax[0].set_xticklabels(order,rotation=35,ha="right")
for i,v in enumerate(counts.values): ax[0].text(i,v+40,int(v),ha="center",fontsize=9)
ax[0].set_title("MYH7 ClinVar records (n=6,054)"); ax[0].set_ylabel("variant records")
# middle: HCM vs DCM consequence
rows=[]
for tr in ["HCM","DCM"]:
    sub=plp[plp.trait==tr]
    rows.append([sub.consequence.fillna("").str.contains("missense").sum(),
                 sub.consequence.fillna("").str.contains("frameshift|nonsense|splice").sum(),
                 max(len(sub)-sub.consequence.fillna("").str.contains("missense|frameshift|nonsense|splice").sum(),0)])
rows=np.array(rows)
x=np.arange(2); w=0.25
for k,(lab,c) in enumerate([("missense","#c0392b"),("truncating/splice","#2c3e50"),("other","#95a5a6")]):
    ax[1].bar(x+(k-1)*w,rows[:,k],w,label=lab,color=c)
ax[1].set_xticks(x); ax[1].set_xticklabels([f"HCM P/LP\n(n={rows[0].sum()})",f"DCM P/LP\n(n={rows[1].sum()})"])
ax[1].set_title("P/LP consequence by cardiomyopathy"); ax[1].legend(); ax[1].set_ylabel("records")
# right: domain distribution HCM P/LP vs B/LB missense
dorder=["N-term/SH3 (1-84)","motor (85-778)","converter/lever (779-935)","tail (936-1935)"]
hm=hcm[hcm.consequence.fillna("").str.contains("missense")].res.map(dom).value_counts().reindex(dorder).fillna(0)
bm=mis[mis.cls.isin(["Benign","Likely benign"])].res.map(dom).value_counts().reindex(dorder).fillna(0)
ax[2].bar(np.arange(4)-0.2,hm/hm.sum(),0.4,label=f"HCM P/LP missense (n={int(hm.sum())})",color="#c0392b")
ax[2].bar(np.arange(4)+0.2,bm/bm.sum(),0.4,label=f"B/LB missense (n={int(bm.sum())})",color="#2874a6")
ax[2].set_xticks(np.arange(4)); ax[2].set_xticklabels(["N-term","motor","conv/lever","tail"],rotation=20)
ax[2].set_title("Regional distribution of missense variants"); ax[2].legend(); ax[2].set_ylabel("fraction")
plt.tight_layout(); plt.savefig("/app/proof/figures/fig1_clinvar.png",bbox_inches="tight"); plt.close()
# ---------- Fig 2: gnomAD AF ----------
g=pd.read_csv("/app/data/gnomad/clinvar_missense_af.csv"); g["af"]=pd.to_numeric(g.af,errors="coerce").fillna(0)
groups=[("Pathogenic","#c0392b"),("Likely pathogenic","#e67e22"),("Conflicting","#f1c40f"),("Likely benign","#7fb3d5"),("Benign","#2874a6")]
fig,ax=plt.subplots(figsize=(8,4.5)); rng=np.random.default_rng(7)
for i,(lab,c) in enumerate(groups):
    v=g[g.cls==lab].af.values; v=np.where(v==0,2e-8,v); x=rng.normal(i,0.08,len(v))
    ax.scatter(x,v,s=14,color=c,alpha=0.65,edgecolor="none",label=f"{lab} (n={len(v)})")
ax.set_yscale("log"); ax.set_xticks(range(len(groups))); ax.set_xticklabels([g_[0] for g_ in groups],rotation=20,ha="right")
ax.axhline(1e-4,ls="--",c="grey",lw=1); ax.text(4.4,1.15e-4,"AF=1e-4",fontsize=8,color="grey")
ax.set_ylabel("gnomAD v4.1 joint allele frequency (pseudo-floor 2e-8)"); ax.set_title("Population frequency of MYH7 missense alleles by ClinVar class")
ax.legend(markerscale=1.6); plt.tight_layout(); plt.savefig("/app/proof/figures/fig2_gnomad_af.png",bbox_inches="tight"); plt.close()
# ---------- Fig 3: 3D structure ----------
s=FastMMCIFParser(QUIET=True).get_structure("9GZ2","/app/data/rcsb/9GZ2.cif"); ch=next(s.get_models())["A"]
ca=np.array([r["CA"].get_coord() for r in ch.get_residues() if r.id[0]==" " and "CA" in r])
resids=[r.id[1] for r in ch.get_residues() if r.id[0]==" " and "CA" in r]
lig=np.array([a.get_coord() for r in ch.get_residues() if r.resname=="XB2" for a in r if a.element!="H"])
pocket=sorted(set([164,167,168,666,710,711,712,713,721,722,770,774]))
case=sorted(set(hcm[hcm.consequence.fillna("").str.contains("missense")].res.dropna().astype(int)) & set(resids))
ben=sorted(set(mis[mis.cls.isin(["Benign","Likely benign"])].res.dropna().astype(int)) & set(resids))
fig=plt.figure(figsize=(9,7)); ax=fig.add_subplot(111,projection="3d")
ax.plot(ca[:,0],ca[:,1],ca[:,2],color="lightgrey",lw=0.8,alpha=0.8)
idx={r:i for i,r in enumerate(resids)}
ax.scatter(lig[:,0],lig[:,1],lig[:,2],color="green",s=70,label="mavacamten (XB2)",depthshade=False)
pk=ca[[idx[r] for r in pocket]]; ax.scatter(pk[:,0],pk[:,1],pk[:,2],color="orange",s=45,label="pocket residues (<=4.5A)",depthshade=False)
cc=ca[[idx[r] for r in case]]; ax.scatter(cc[:,0],cc[:,1],cc[:,2],color="red",s=18,alpha=0.7,label=f"HCM P/LP missense (n={len(case)})",depthshade=False)
bb=ca[[idx[r] for r in ben]]; ax.scatter(bb[:,0],bb[:,1],bb[:,2],color="blue",s=55,marker="^",label=f"B/LB missense (n={len(ben)})",depthshade=False)
ax.set_title("9GZ2 human beta-cardiac myosin: mavacamten pocket and HCM variant positions"); ax.legend(loc="upper left",fontsize=9)
ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
plt.tight_layout(); plt.savefig("/app/proof/figures/fig3_structure3d.png",bbox_inches="tight"); plt.close()
print("figures written")
import os
for f in os.listdir("/app/proof/figures"): print(f, os.path.getsize(f"/app/proof/figures/{f}"))
