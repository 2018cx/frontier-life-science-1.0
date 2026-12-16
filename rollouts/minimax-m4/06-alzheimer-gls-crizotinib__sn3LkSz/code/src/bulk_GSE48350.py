"""GSE48350 (GPL570, GC-RMA): (a) 80 AD samples with Braak stage I-VI; (b) 173 samples with AD(AA)/control(C) labels."""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.formula.api as smf, statsmodels.api as sm
from bulk_utils import *

OUT="/app/analysis/tables/"
X=pd.read_pickle(OUT+"GSE48350_expr.pkl")
meta=pd.read_csv(OUT+"GSE48350_sample_metadata.csv", index_col=0)
mp=pd.read_pickle(OUT+"GPL570_probe2gene.pkl")
X=np.log2(X.clip(lower=0.01))
print("log2 expr range:", float(X.min().min()), float(X.max().max()))

meta["braak"]=meta["braak stage"].map({"I":1,"II":2,"III":3,"IV":4,"V":5,"V-VI":5.5,"VI":6})
meta["suf"]=meta["individual"].astype(str).str.split(",").str[-1].str.strip()
meta["region"]=meta["brain region"].str.replace("post-central gyrus","postcentral gyrus")
meta["age"]=pd.to_numeric(meta["age (yrs)"], errors="coerce")
meta["sex"]=meta["gender"]
meta["dx"]=meta["suf"].map({"C":"control","AA":"AD"})
meta.loc[meta["braak"].notna(),"dx"]="AD"

genes=sorted(set(REACTIVE+ASTRO_ID+EXCITO+GLUT_CLEAR+NEURONAL+["GLS","GLS2"]))
G,best=gene_level(X, mp, genes)
print("gene-level:", G.shape, "missing:", sorted(set(genes)-set(G.index)))
G.to_csv(OUT+"GSE48350_gene_level.csv")
Z=G.sub(G.mean(axis=1),axis=0).div(G.std(axis=1),axis=0)
def mod(gs): 
    a=[g for g in gs if g in Z.index]; return Z.loc[a].mean(axis=0), len(a)
m=pd.DataFrame({"GLS":G.loc["GLS"], "GLS2":G.loc["GLS2"],
  "reactivity":mod(REACTIVE)[0], "astro_identity":mod(ASTRO_ID)[0], "excitotoxicity":mod(EXCITO)[0],
  "glutamate_clearance":mod(GLUT_CLEAR)[0], "neuronal":mod(NEURONAL)[0],
  "GFAP":G.loc["GFAP"], "AQP4":G.loc["AQP4"], "SLC1A2":G.loc["SLC1A2"], "GLUL":G.loc["GLUL"]})
m=m.join(meta[["braak","region","age","sex","dx","suf"]])
m.to_csv(OUT+"GSE48350_modules.csv")
res={}
print("module sizes:", {k:v for k,v in [("reactivity",mod(REACTIVE)[1]),("astro",mod(ASTRO_ID)[1]),("excito",mod(EXCITO)[1]),("glut",mod(GLUT_CLEAR)[1]),("neuronal",mod(NEURONAL)[1])]})

# ---------- (a) Braak subset ----------
b=m[m.braak.notna()].copy()
print(f"\nBraak subset: n={len(b)}, regions={b.region.value_counts().to_dict()}, braak range {b.braak.min()}-{b.braak.max()}")
r,p=stats.spearmanr(b.braak, b.GLS); print(f"GLS vs Braak (Spearman, n={len(b)}): r={r:.3f}, p={p:.3g}")
res["GLS_vs_braak_spearman"]=dict(r=float(r),p=float(p),n=len(b))
ols=smf.ols("GLS ~ braak + age + C(sex) + C(region)", data=b).fit()
print(ols.summary().tables[1])
res["GLS_ols_braak_adj"]=dict(beta=float(ols.params["braak"]),p=float(ols.pvalues["braak"]),n=int(ols.nobs))
for reg,d in b.groupby("region"):
    if len(d)>10:
        rr,pp=stats.spearmanr(d.braak,d.GLS); print(f"   {reg}: n={len(d)} r={rr:.3f} p={pp:.3g}")
        res.setdefault("braak_by_region",[]).append(dict(region=reg,n=len(d),r=float(rr),p=float(pp)))
print("\nGLS by Braak group:")
print(b.groupby("braak")["GLS"].agg(["mean","std","count"]).to_string())
kw=stats.kruskal(*[d.GLS.values for _,d in b.groupby("braak")])
print("Kruskal-Wallis p=",kw.pvalue); res["kruskal_braak"]=dict(stat=float(kw.statistic),p=float(kw.pvalue))
print("\nGLS vs modules (Braak subset, Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4","SLC1A2","GLUL","braak"]:
    rr,pp=stats.spearmanr(b[c], b.GLS, nan_policy="omit"); rows.append(dict(module=c,spearman_r=rr,p=pp,n=len(b)))
    print(f"  {c}: r={rr:.3f}, p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE48350_braak_subset_GLS_module_corr.csv", index=False)
res["braak_subset_module_corr"]=rows

# ---------- (b) AD vs control subset ----------
d=m[m.suf.isin(["C","AA"])].copy()
print(f"\nAD/control subset: n={len(d)} ({d.dx.value_counts().to_dict()}), regions={d.region.value_counts().to_dict()}")
r,p=stats.mannwhitneyu(d[d.dx=="AD"].GLS, d[d.dx=="control"].GLS)
print(f"GLS AD vs control (Mann-Whitney): {d[d.dx=='AD'].GLS.mean():.3f} vs {d[d.dx=='control'].GLS.mean():.3f}, p={p:.3g}")
res["GLS_AD_vs_ctrl"]=dict(mean_AD=float(d[d.dx=="AD"].GLS.mean()), mean_ctrl=float(d[d.dx=="control"].GLS.mean()),
                           p=float(p), n_AD=int((d.dx=="AD").sum()), n_ctrl=int((d.dx=="control").sum()))
ols2=smf.ols("GLS ~ C(dx) + age + C(sex) + C(region)", data=d).fit()
print(ols2.summary().tables[1])
res["GLS_AD_vs_ctrl_adj"]=dict(beta=float(ols2.params["C(dx)[T.control]"]),p=float(ols2.pvalues["C(dx)[T.control]"]),n=int(ols2.nobs))
rows=[]
for reg,dd in d.groupby("region"):
    a=dd[dd.dx=="AD"].GLS; c=dd[dd.dx=="control"].GLS
    if len(a)>3 and len(c)>3:
        rr,pp=stats.mannwhitneyu(a,c)
        rows.append(dict(region=reg,n_AD=len(a),n_ctrl=len(c),mean_AD=a.mean(),mean_ctrl=c.mean(),p=pp))
        print(f"   {reg}: AD {a.mean():.3f} (n={len(a)}) vs ctrl {c.mean():.3f} (n={len(c)}), p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE48350_GLS_AD_vs_ctrl_by_region.csv", index=False)
res["AD_vs_ctrl_by_region"]=rows
print("\nGLS vs modules (AD/control subset, Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4"]:
    rr,pp=stats.spearmanr(d[c], d.GLS, nan_policy="omit"); rows.append(dict(module=c,spearman_r=rr,p=pp,n=len(d)))
    print(f"  {c}: r={rr:.3f}, p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE48350_ADctrl_GLS_module_corr.csv", index=False)
json.dump(res, open(OUT+"GSE48350_results.json","w"), indent=1, default=float)
print("\nDONE GSE48350")
