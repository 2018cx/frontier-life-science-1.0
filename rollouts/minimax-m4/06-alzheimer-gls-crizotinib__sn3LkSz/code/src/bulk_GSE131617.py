"""GSE131617 (GPL5175, HuGene 1.0 ST): 71 subjects x 3 cortical regions, Braak NFT stage 0/I-II/III-IV/V-VI."""
import sys; sys.path.insert(0,'/app/analysis/src')
import pandas as pd, numpy as np, json
from scipy import stats
import statsmodels.formula.api as smf
from bulk_utils import *

OUT="/app/analysis/tables/"
X=pd.read_pickle(OUT+"GSE131617_expr.pkl")
meta=pd.read_csv(OUT+"GSE131617_sample_metadata.csv", index_col=0)
mp=pd.read_pickle(OUT+"GPL5175_probe2gene.pkl")
genes=sorted(set(REACTIVE+ASTRO_ID+EXCITO+GLUT_CLEAR+NEURONAL+["GLS","GLS2"]))
G,best=gene_level(X, mp, genes)
print("gene-level matrix:", G.shape, "| missing genes:", sorted(set(genes)-set(G.index)))
G.to_csv(OUT+"GSE131617_gene_level.csv")

# metadata
meta["braak"]=meta["braak nft stage"].map({"0":0,"I-II":1,"III-IV":2,"V-VI":3})
meta["braak_mid"]=meta["braak nft stage"].map({"0":0.0,"I-II":1.5,"III-IV":3.5,"V-VI":5.5})
meta["sex"]=meta["Sex"].map({"M":"M","F":"F"})
meta["region"]=meta["tissue region"].str.extract(r"\((\w+)\)")
print(meta.groupby(["braak","region"]).size().unstack())

def zscore(df): return df.sub(df.mean(axis=1), axis=0).div(df.std(axis=1), axis=0)
Z=zscore(G)
avail_react=[g for g in REACTIVE if g in Z.index]; avail_astro=[g for g in ASTRO_ID if g in Z.index]
avail_exc=[g for g in EXCITO if g in Z.index]; avail_neur=[g for g in NEURONAL if g in Z.index]
avail_glut=[g for g in GLUT_CLEAR if g in Z.index]
print("module genes:", len(avail_react), len(avail_astro), len(avail_exc), len(avail_neur))
mod=pd.DataFrame({
 "GLS":G.loc["GLS"], "GLS2":G.loc["GLS2"] if "GLS2" in G.index else np.nan,
 "reactivity":Z.loc[avail_react].mean(axis=0),
 "astro_identity":Z.loc[avail_astro].mean(axis=0),
 "excitotoxicity":Z.loc[avail_exc].mean(axis=0),
 "glutamate_clearance":Z.loc[avail_glut].mean(axis=0),
 "neuronal":Z.loc[avail_neur].mean(axis=0),
 "GFAP":G.loc["GFAP"], "AQP4":G.loc["AQP4"], "SLC1A2":G.loc["SLC1A2"], "GLUL":G.loc["GLUL"],
})
mod=mod.join(meta[["braak","braak_mid","region","sex","subject id"]])
mod.to_csv(OUT+"GSE131617_modules.csv")

res={}
# --- GLS vs Braak (sample level, Spearman) ---
r,p=stats.spearmanr(mod["braak"], mod["GLS"], nan_policy="omit")
res["GLS_vs_braak_spearman"]=dict(r=float(r),p=float(p),n=int(mod["braak"].notna().sum()))
print(f"\nGLS vs Braak (all samples, Spearman): r={r:.3f}, p={p:.3g}, n={len(mod)}")

# --- per region ---
rows=[]
for reg, d in mod.groupby("region"):
    r,p=stats.spearmanr(d["braak"], d["GLS"])
    rows.append(dict(region=reg, n=len(d), spearman_r=r, p=p, mean_GLS=d["GLS"].mean()))
    print(f"  {reg}: Spearman r={r:.3f}, p={p:.3g}, n={len(d)}")
df_reg=pd.DataFrame(rows); df_reg.to_csv(OUT+"GSE131617_GLS_braak_by_region.csv", index=False)
res["GLS_vs_braak_by_region"]=rows

# --- subject-level (mean across 3 regions) ---
subj=mod.groupby("subject id").agg(GLS=("GLS","mean"), braak=("braak","first"), braak_mid=("braak_mid","first"),
                                   sex=("sex","first"), reactivity=("reactivity","mean"),
                                   excitotoxicity=("excitotoxicity","mean"), glutamate_clearance=("glutamate_clearance","mean"), astro_identity=("astro_identity","mean"),
                                   neuronal=("neuronal","mean"), GFAP=("GFAP","mean"), AQP4=("AQP4","mean"))
subj.to_csv(OUT+"GSE131617_subject_level.csv")
r,p=stats.spearmanr(subj["braak"], subj["GLS"])
print(f"\nSubject level (mean of 3 regions) GLS vs Braak: Spearman r={r:.3f}, p={p:.3g}, n={len(subj)}")
res["subject_GLS_vs_braak_spearman"]=dict(r=float(r),p=float(p),n=len(subj))
m=smf.ols("GLS ~ braak_mid + C(sex)", data=subj).fit()
print(m.summary().tables[1])
res["subject_GLS_ols_braak"]=dict(beta=float(m.params["braak_mid"]), p=float(m.pvalues["braak_mid"]), n=int(m.nobs))

# --- group means ---
g=mod.groupby("braak")["GLS"].agg(["mean","std","count"])
print("\nGLS by Braak group (sample level):\n", g)
res["GLS_by_braak_group"]=g.reset_index().to_dict("records")
kw=stats.kruskal(*[d["GLS"].values for _,d in mod.groupby("braak")])
res["kruskal_braak"]=dict(stat=float(kw.statistic), p=float(kw.pvalue))
print("Kruskal-Wallis p =", kw.pvalue)

# --- GLS vs modules ---
print("\nGLS vs module scores (sample level, Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4","SLC1A2","GLUL"]:
    r,p=stats.spearmanr(mod[c], mod["GLS"], nan_policy="omit")
    rows.append(dict(module=c, spearman_r=r, p=p, n=len(mod)))
    print(f"  {c}: r={r:.3f}, p={p:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE131617_GLS_module_correlations.csv", index=False)
res["GLS_module_corr"]=rows

# --- subject-level module correlations ---
print("\nGLS vs module scores (subject level, Spearman):")
rows=[]
for c in ["reactivity","astro_identity","excitotoxicity","glutamate_clearance","neuronal","GFAP","AQP4"]:
    r,p=stats.spearmanr(subj[c], subj["GLS"])
    rows.append(dict(module=c, spearman_r=r, p=p, n=len(subj)))
    print(f"  {c}: r={r:.3f}, p={p:.3g}")
pd.DataFrame(rows).to_csv(OUT+"GSE131617_subject_GLS_module_correlations.csv", index=False)

# --- partial correlation: GLS vs excitotoxicity | reactivity, neuronal, braak ---
import statsmodels.api as sm
def partial_corr(x, y, covs, data):
    X=sm.add_constant(data[covs])
    rx=sm.OLS(data[x], X, missing="drop").fit().resid
    ry=sm.OLS(data[y], X, missing="drop").fit().resid
    r,p=stats.pearsonr(rx, ry)
    return r,p
for name,covs in [("unadjusted",[]), ("braak",["braak_mid"]), ("reactivity",["reactivity"]),
                  ("neuronal",["neuronal"]), ("reactivity+neuronal+braak",["reactivity","neuronal","braak_mid"])]:
    if covs:
        r,p=partial_corr("GLS","excitotoxicity",covs,subj)
    else:
        r,p=stats.pearsonr(subj["GLS"], subj["excitotoxicity"])
    print(f"  partial corr GLS~excitotoxicity | {name}: r={r:.3f}, p={p:.3g}")
    res.setdefault("partial_GLS_excito",[]).append(dict(adjust=name, r=float(r), p=float(p)))

# --- mediation: braak -> reactivity -> GLS ---
import numpy as np
def mediate(a, mname, b, data, n_boot=5000, seed=0):
    rng=np.random.default_rng(seed)
    a_model=smf.ols(f"{a} ~ {mname}", data=data).fit()
    b_model=smf.ols(f"{b} ~ {mname} + {a}", data=data).fit()
    c_model=smf.ols(f"{b} ~ {a}", data=data).fit()
    ind=a_model.params[mname]*b_model.params[mname]
    boot=[]
    idx=np.arange(len(data))
    for _ in range(n_boot):
        s=data.iloc[rng.choice(idx, len(idx), replace=True)]
        try:
            am=smf.ols(f"{a} ~ {mname}", data=s).fit(); bm=smf.ols(f"{b} ~ {mname} + {a}", data=s).fit()
            boot.append(am.params[mname]*bm.params[mname])
        except Exception:
            pass
    boot=np.array(boot)
    return dict(a_to_m=float(a_model.params[mname]), a_to_m_p=float(a_model.pvalues[mname]),
                direct=float(b_model.params[a]), direct_p=float(b_model.pvalues[a]),
                m_to_b=float(b_model.params[mname]), m_to_b_p=float(b_model.pvalues[mname]),
                total=float(c_model.params[a]), total_p=float(c_model.pvalues[a]),
                indirect=float(ind), ci_low=float(np.percentile(boot,2.5)), ci_high=float(np.percentile(boot,97.5)),
                prop_mediated=float(ind/c_model.params[a]))
med=mediate("braak_mid","reactivity","GLS",subj)
print("\nMediation braak -> reactivity -> GLS:", json.dumps(med, indent=1))
res["mediation_braak_reactivity_GLS"]=med
med2=mediate("braak_mid","GLS","excitotoxicity",subj)
print("Mediation braak -> GLS -> excitotoxicity:", json.dumps(med2, indent=1))
res["mediation_braak_GLS_excito"]=med2

json.dump(res, open(OUT+"GSE131617_results.json","w"), indent=1, default=float)
print("\nDONE GSE131617")
