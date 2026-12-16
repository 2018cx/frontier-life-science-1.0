"""GSE106241 (Agilent custom exon array, GPL24170): inferior temporal cortex, n=60, Braak 0-6, age/sex/APOE/Abeta42."""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.formula.api as smf
from bulk_utils import *
OUT="/app/analysis/tables/"
X=pd.read_pickle(OUT+"GSE106241_expr.pkl")
meta=pd.read_csv(OUT+"GSE106241_sample_metadata.csv", index_col=0)
ann=pd.read_pickle(OUT+"GPL24170_annot.pkl")
ann["GeneSymbol"]=ann["GeneSymbol"].fillna("").astype(str).str.strip()
mp=ann[ann.GeneSymbol!=""][["ID","GeneSymbol"]].rename(columns={"ID":"probe","GeneSymbol":"symbol"})
mp=mp.assign(probe=mp.probe.astype(str))
print("matrix probes:", X.shape[0], "| annotated probes:", mp.probe.nunique(), "| overlap:", len(set(mp.probe)&set(X.index.astype(str))))
X.index=X.index.astype(str)
X=np.log2(X.clip(lower=1.0))
meta["braak"]=pd.to_numeric(meta["braak stage"], errors="coerce")
meta["age"]=pd.to_numeric(meta["age"], errors="coerce")
meta["sex"]=pd.to_numeric(meta["sex (1= female, 2= male)"], errors="coerce").map({1:"F",2:"M"})
meta["apoe"]=pd.to_numeric(meta["apoe (additive) (0=0 copies of apoee4, 1=1 copy of 2=two copies of apoee4)".split("(")[0]] if False else meta[[c for c in meta.columns if c.startswith("apoe")][0]], errors="coerce")
meta["abeta42"]=pd.to_numeric(meta["amyloid-beta 42 levels"], errors="coerce")
genes=sorted(set(REACTIVE+ASTRO_ID+EXCITO+GLUT_CLEAR+NEURONAL+["GLS","GLS2"]))
G,best=gene_level(X, mp, genes)
print("gene-level:", G.shape, "| missing:", sorted(set(genes)-set(G.index)))
G.to_csv(OUT+"GSE106241_gene_level.csv")
Z=G.sub(G.mean(axis=1),axis=0).div(G.std(axis=1),axis=0)
def mod(gs):
    a=[g for g in gs if g in Z.index]; return Z.loc[a].mean(axis=0), len(a)
m=pd.DataFrame({"GLS":G.loc["GLS"], "GLS2":G.loc["GLS2"] if "GLS2" in G.index else np.nan,
  "reactivity":mod(REACTIVE)[0], "astro_identity":mod(ASTRO_ID)[0], "excitotoxicity":mod(EXCITO)[0],
  "glutamate_clearance":mod(GLUT_CLEAR)[0], "neuronal":mod(NEURONAL)[0],
  "GFAP":G.loc["GFAP"], "AQP4":G.loc["AQP4"], "SLC1A2":G.loc["SLC1A2"], "GLUL":G.loc["GLUL"]})
m=m.join(meta[["braak","age","sex","apoe","abeta42"]])
m.to_csv(OUT+"GSE106241_modules.csv")
print("module sizes:", {k:mod(v)[1] for k,v in [("reactivity",REACTIVE),("astro",ASTRO_ID),("excito",EXCITO),("glut",GLUT_CLEAR),("neuronal",NEURONAL)]})
res={}
r,p=stats.spearmanr(m.braak, m.GLS); print(f"\nGLS vs Braak (Spearman n={len(m)}): r={r:.3f}, p={p:.3g}")
res["GLS_vs_braak_spearman"]=dict(r=float(r),p=float(p),n=len(m))
ols=smf.ols("GLS ~ braak + age + C(sex)", data=m).fit(); print(ols.summary().tables[1])
res["GLS_ols_braak_adj"]=dict(beta=float(ols.params["braak"]),p=float(ols.pvalues["braak"]),n=int(ols.nobs))
print("\nGLS by Braak:"); print(m.groupby("braak")["GLS"].agg(["mean","std","count"]).to_string())
kw=stats.kruskal(*[d.GLS.values for _,d in m.groupby("braak")]); print("Kruskal p=",kw.pvalue)
res["kruskal"]=dict(stat=float(kw.statistic),p=float(kw.pvalue))
print("\nGLS vs modules (Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4","SLC1A2","GLUL","abeta42","age"]:
    rr,pp=stats.spearmanr(m[c], m.GLS, nan_policy="omit"); rows.append(dict(module=c,spearman_r=rr,p=pp,n=int(m[c].notna().sum())))
    print(f"  {c}: r={rr:.3f}, p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE106241_GLS_module_corr.csv", index=False)
res["module_corr"]=rows
# probe-level GLS
probes=sorted(mp[mp.symbol.isin(["GLS","GLS2"])].probe.unique())
rows=[]
for pr in probes:
    if pr not in X.index: continue
    v=X.loc[pr]; rr,pp=stats.spearmanr(m.braak,v); rs,ps=stats.spearmanr(m["reactivity"],v)
    rows.append(dict(probe=pr, symbol=mp[mp.probe==pr].symbol.iloc[0], mean_log2=float(v.mean()), braak_r=rr, braak_p=pp, react_r=rs, react_p=ps))
pd.DataFrame(rows).sort_values("mean_log2",ascending=False).to_csv(OUT+"GSE106241_GLS_probe_level.csv", index=False)
print("\nGLS probe level:"); print(pd.DataFrame(rows).sort_values("mean_log2",ascending=False).to_string(index=False))
print("\nprobe used for GLS:", best["GLS"])
json.dump(res, open(OUT+"GSE106241_results.json","w"), indent=1, default=float)
print("DONE GSE106241")
