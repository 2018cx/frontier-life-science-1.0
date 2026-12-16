"""GSE29652 (GPL570): laser-capture-microdissected astrocytes from temporal cortex, n=18, Braak I-II / III-IV / V-VI, APOE e4+/-."""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.formula.api as smf
from bulk_utils import *
OUT="/app/analysis/tables/"
X=pd.read_pickle(OUT+"GSE29652_expr.pkl")
meta=pd.read_csv(OUT+"GSE29652_sample_metadata.csv", index_col=0)
mp=pd.read_pickle(OUT+"GPL570_probe2gene.pkl")
X=np.log2(X.clip(lower=1.0))
meta["braak"]=meta["braak stage"].map({"Braak I-II":1,"Braak III-IV":2,"Braak V-VI":3})
meta["braak_mid"]=meta["braak stage"].map({"Braak I-II":1.5,"Braak III-IV":3.5,"Braak V-VI":5.5})
meta["apoe"]=meta["apoe status"].map({"APOE e4+":"e4+","APOE e4-":"e4-"})
genes=sorted(set(REACTIVE+ASTRO_ID+EXCITO+GLUT_CLEAR+["GLS","GLS2"]))
G,best=gene_level(X, mp, genes)
print("gene-level:", G.shape, "| missing:", sorted(set(genes)-set(G.index)))
G.to_csv(OUT+"GSE29652_gene_level.csv")
Z=G.sub(G.mean(axis=1),axis=0).div(G.std(axis=1),axis=0)
def mod(gs):
    a=[g for g in gs if g in Z.index]; return Z.loc[a].mean(axis=0), len(a)
m=pd.DataFrame({"GLS":G.loc["GLS"], "GLS2":G.loc["GLS2"],
  "reactivity":mod(REACTIVE)[0], "astro_identity":mod(ASTRO_ID)[0], "excitotoxicity":mod(EXCITO)[0],
  "glutamate_clearance":mod(GLUT_CLEAR)[0],
  "GFAP":G.loc["GFAP"], "AQP4":G.loc["AQP4"], "SLC1A2":G.loc["SLC1A2"], "GLUL":G.loc["GLUL"], "VIM":G.loc["VIM"]})
m=m.join(meta[["braak","braak_mid","apoe","title"]])
m.to_csv(OUT+"GSE29652_modules.csv")
res={}
print(m.groupby("braak")[["GLS","GFAP","reactivity","SLC1A2","GLUL"]].mean().to_string())
r,p=stats.spearmanr(m.braak, m.GLS); print(f"\nGLS vs Braak (astrocytes, Spearman n={len(m)}): r={r:.3f}, p={p:.3g}")
res["GLS_vs_braak_spearman"]=dict(r=float(r),p=float(p),n=len(m))
ols=smf.ols("GLS ~ braak_mid + C(apoe)", data=m).fit(); print(ols.summary().tables[1])
res["GLS_ols_braak_adj_apoe"]=dict(beta=float(ols.params["braak_mid"]),p=float(ols.pvalues["braak_mid"]),n=int(ols.nobs))
kw=stats.kruskal(*[d.GLS.values for _,d in m.groupby("braak")]); print("Kruskal p=",kw.pvalue)
res["kruskal"]=dict(stat=float(kw.statistic),p=float(kw.pvalue))
print("\nGLS vs modules within astrocytes (Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","GFAP","AQP4","SLC1A2","GLUL","VIM"]:
    rr,pp=stats.spearmanr(m[c], m.GLS, nan_policy="omit"); rows.append(dict(module=c,spearman_r=rr,p=pp,n=len(m)))
    print(f"  {c}: r={rr:.3f}, p={pp:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE29652_GLS_module_corr.csv", index=False)
res["module_corr"]=rows
# probe level
probes=sorted(mp[mp.symbol.isin(["GLS","GLS2"])].probe.unique())
rows=[]
for pr in probes:
    if pr not in X.index: continue
    v=X.loc[pr]; rr,pp=stats.spearmanr(m.braak,v); rs,ps=stats.spearmanr(m["reactivity"],v)
    rows.append(dict(probe=pr, symbol=mp[mp.probe==pr].symbol.iloc[0], mean_log2=float(v.mean()), braak_r=rr, braak_p=pp, react_r=rs, react_p=ps))
pd.DataFrame(rows).sort_values("mean_log2",ascending=False).to_csv(OUT+"GSE29652_GLS_probe_level.csv", index=False)
print("\nGLS probe level:"); print(pd.DataFrame(rows).sort_values("mean_log2",ascending=False).to_string(index=False))
print("probe used:", best["GLS"])
json.dump(res, open(OUT+"GSE29652_results.json","w"), indent=1, default=float)
print("DONE GSE29652")
