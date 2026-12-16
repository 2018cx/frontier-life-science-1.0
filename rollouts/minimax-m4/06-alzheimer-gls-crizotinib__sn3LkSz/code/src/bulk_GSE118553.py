"""GSE118553 (Illumina HumanHT-12, GPL10558): 401 samples, temporal cortex / cerebellum / frontal cortex?
Groups: AD (167), AsymAD (134), control (100)."""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.formula.api as smf
from bulk_utils import *
OUT="/app/analysis/tables/"
Xq=pd.read_pickle(OUT+"GSE118553_processed_expr.pkl")   # author-processed: MLE background correction, log2, RSN
print("expr (processed, log2):", Xq.shape)
meta=pd.read_csv(OUT+"GSE118553_sample_metadata.csv", index_col=0)
meta=meta.loc[Xq.columns]
print("meta:", meta.shape, meta["tissue"].value_counts().to_dict(), meta["disease state"].value_counts().to_dict())
ann=pd.read_pickle(OUT+"GPL10558_annot.pkl")
mp=ann[["ID","Symbol"]].dropna().rename(columns={"ID":"probe","Symbol":"symbol"})
mp=mp[mp.symbol.astype(str).str.strip()!=""]
mp["probe"]=mp.probe.astype(str)
print("probe map:", mp.shape, "overlap with matrix:", len(set(mp.probe)&set(Xq.index.astype(str))))
genes=sorted(set(REACTIVE+ASTRO_ID+EXCITO+GLUT_CLEAR+NEURONAL+["GLS","GLS2"]))
G,best=gene_level(Xq, mp, genes)
print("gene-level:", G.shape, "| missing:", sorted(set(genes)-set(G.index)))
G.to_csv(OUT+"GSE118553_gene_level.csv")
Z=G.sub(G.mean(axis=1),axis=0).div(G.std(axis=1),axis=0)
def mod(gs):
    a=[g for g in gs if g in Z.index]; return Z.loc[a].mean(axis=0), len(a)
m=pd.DataFrame({"GLS":G.loc["GLS"], "GLS2":G.loc["GLS2"],
  "reactivity":mod(REACTIVE)[0], "astro_identity":mod(ASTRO_ID)[0], "excitotoxicity":mod(EXCITO)[0],
  "glutamate_clearance":mod(GLUT_CLEAR)[0], "neuronal":mod(NEURONAL)[0],
  "GFAP":G.loc["GFAP"], "AQP4":G.loc["AQP4"]})
m=m.join(meta[["disease state","tissue","age","gender"]])
m["age"]=pd.to_numeric(m["age"], errors="coerce")
m.to_csv(OUT+"GSE118553_modules.csv")
res={}
print("\nGLS by disease state and tissue:")
print(m.groupby(["tissue","disease state"])["GLS"].agg(["mean","std","count"]).to_string())
for t,d in m.groupby("tissue"):
    ad=d[d["disease state"]=="AD"].GLS; ct=d[d["disease state"]=="control"].GLS
    u,p=stats.mannwhitneyu(ad,ct)
    print(f"  {t}: AD {ad.mean():.3f} (n={len(ad)}) vs control {ct.mean():.3f} (n={len(ct)}), p={p:.3g}")
    res.setdefault("by_tissue",[]).append(dict(tissue=t, mean_AD=float(ad.mean()), mean_ctrl=float(ct.mean()), p=float(p), n_AD=len(ad), n_ctrl=len(ct)))
ols=smf.ols("GLS ~ C(Q('disease state')) + age + C(gender) + C(tissue)", data=m).fit()
print(ols.summary().tables[1])
res["ols"]={k: float(v) for k,v in ols.params.items()}
res["ols_p"]={k: float(v) for k,v in ols.pvalues.items()}
print("\nGLS vs modules (Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4"]:
    rr,pp=stats.spearmanr(m[c], m.GLS, nan_policy="omit"); rows.append(dict(module=c,spearman_r=rr,p=pp,n=len(m)))
    print(f"  {c}: r={rr:.3f}, p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE118553_GLS_module_corr.csv", index=False)
res["module_corr"]=rows
# probe-level GLS
probes=sorted(mp[mp.symbol.isin(["GLS","GLS2"])].probe.unique())
rows=[]
for pr in probes:
    if pr not in Xq.index.astype(str): continue
    v=Xq.loc[pr]
    d=m["disease state"]
    rows.append(dict(probe=pr, symbol=mp[mp.probe==pr].symbol.iloc[0], mean=float(v.mean()),
                     AD=float(v[d=="AD"].mean()), AsymAD=float(v[d=="AsymAD"].mean()), ctrl=float(v[d=="control"].mean()),
                     p_AD_vs_ctrl=float(stats.mannwhitneyu(v[d=="AD"], v[d=="control"]).pvalue)))
pd.DataFrame(rows).sort_values("mean",ascending=False).to_csv(OUT+"GSE118553_GLS_probe_level.csv", index=False)
print("\nGLS probe level:"); print(pd.DataFrame(rows).sort_values("mean",ascending=False).to_string(index=False))
json.dump(res, open(OUT+"GSE118553_results.json","w"), indent=1, default=float)
print("DONE GSE118553")
