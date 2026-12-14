#!/usr/bin/env python3
"""SEA-AD v2: ordinal LATE trend, specificity controls (glycolysis, housekeeping),
and consolidated adjusted models for IFN/TYK2 vs TDP-43 (LATE) pathology."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, anndata as ad
import statsmodels.api as sm
from scipy import stats
from statsmodels.stats.multitest import multipletests

DATA="/app/analysis/data/seaad"; OUT="/app/analysis/results"
ISG=["IFIT1","IFIT2","IFIT3","ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","IFI6","IFI27",
"IFI44","IFI44L","STAT1","IRF7","IRF9","IFITM1","IFITM3","BST2","RSAD2","USP18","HERC5","XAF1",
"TRIM22","GBP1","GBP2","ISG20","PLSCR1","EIF2AK2","CXCL10"]
GLY=["HK2","PFKP","ALDOA","GAPDH","ENO1","PKM","LDHA","TPI1","PGK1"]
HK=["ACTB","RPL13A","PPIA","HPRT1","TBP"]
OADC={"Not AD":0,"Low":1,"Intermediate":2,"High":3}
LATE={"Not Identified":0,"LATE Stage 1":1,"LATE Stage 2":2,"LATE Stage 3":3}

def load(fname,label):
    a=ad.read_h5ad(f"{DATA}/{fname}"); meta=a.obs.copy(); X=np.asarray(a.X)
    groups=meta.groupby(["Donor ID","Brain Region"], observed=True).indices
    rows=[]; Cs=[]; genes=list(a.var.index)
    for (donor,region),ii in groups.items():
        m=meta.iloc[ii]
        rows.append(dict(donor=donor,region=region,cell_class=label,n_nuclei=int(m["Number of nuclei"].sum()),
            LATE=m["LATE"].iloc[0],OADC=m["Overall AD neuropathological Change"].iloc[0],
            age=float(m["Age at Death"].iloc[0]),sex=str(m["Sex"].iloc[0]),
            PMI=float(m["PMI"].iloc[0]) if pd.notna(m["PMI"].iloc[0]) else np.nan,
            RIN=float(m["RIN"].iloc[0]) if pd.notna(m["RIN"].iloc[0]) else np.nan,
            APOE=str(m["APOE Genotype"].iloc[0])))
        Cs.append(np.asarray(X[ii].sum(axis=0)).ravel())
    M=pd.DataFrame(rows); C=pd.DataFrame(Cs,columns=genes)
    lib=C.sum(axis=1); logcpm=np.log2(C.div(lib,axis=0)*1e6+0.5)
    return M,logcpm

def score(logcpm, panel, region):
    avail=[g for g in panel if g in logcpm.columns]
    sub=logcpm[avail]
    mu=sub.groupby(region).transform("mean")
    sd=sub.groupby(region).transform(lambda d: d.std(ddof=0)).replace(0,np.nan)
    z=(sub-mu)/sd
    return z.mean(axis=1), avail

def ols(F, outcome, predictor):
    d=F.copy(); d["sexM"]=(d.sex=="Male").astype(int); d["lognuc"]=np.log10(d.n_nuclei)
    feats=[predictor,"oadc_ord","age","sexM","PMI","RIN","lognuc"]
    d=d.dropna(subset=feats+[outcome])
    if "region" in d.columns and d.region.nunique()>1:
        d=pd.concat([d,pd.get_dummies(d.region,prefix="reg",drop_first=True).astype(float)],axis=1)
        feats+=[c for c in d.columns if c.startswith("reg_")]
    X=sm.add_constant(d[feats].astype(float))
    try:
        if d.donor.nunique()<len(d):
            return sm.OLS(d[outcome].astype(float),X).fit(cov_type="cluster",cov_kwds={"groups":d.donor})
        return sm.OLS(d[outcome].astype(float),X).fit()
    except Exception:
        return sm.OLS(d[outcome].astype(float),X).fit()

allrows=[]
for label,fname in [("Immune","SEAAD_Immune_pseudobulk.h5ad"),
                    ("Astrocyte","SEAAD_Astrocyte_pseudobulk.h5ad"),
                    ("DG_neuron","SEAAD_DG_pseudobulk.h5ad")]:
    M,logcpm=load(fname,label)
    M["late_ord"]=M.LATE.map(LATE); M["oadc_ord"]=M.OADC.map(OADC)
    M["LATE_pos"]=(M.late_ord>=1).astype(int); M["is_AD"]=M.OADC.isin(["Intermediate","High"]).astype(int)
    M["apoe4"]=M.APOE.apply(lambda s:1 if "4" in s else 0)
    sISG,avISG=score(logcpm,ISG,M.region); sGLY,avGLY=score(logcpm,GLY,M.region); sHK,avHK=score(logcpm,HK,M.region)
    M["ISG"]=sISG; M["GLYCOLYSIS"]=sGLY; M["HOUSEKEEPING"]=sHK; M["TYK2"]=logcpm["TYK2"]
    F=M[(M.LATE!="Unclassifiable")&(M.n_nuclei>=50)].copy()
    print("\n"+"="*18,label,"(n rows",len(F),", donors",F.donor.nunique(),")")
    for region in (["HIP","MTG"] if label!="DG_neuron" else ["HIP"]):
        Fr=F[F.region==region] if region in set(F.region) else F
        for pred,pname in [("LATE_pos","binary LATE+"),("late_ord","ordinal LATE 0-3")]:
            for outcome in ["ISG","TYK2","GLYCOLYSIS","HOUSEKEEPING"]:
                r=ols(Fr,outcome,pred)
                allrows.append(dict(cell_class=label,region=region,predictor=pname,outcome=outcome,
                    coef=r.params[pred],p=r.pvalues[pred],oadc_coef=r.params["oadc_ord"],
                    oadc_p=r.pvalues["oadc_ord"],n=int(r.nobs)))
        # Spearman trend with LATE stage
        rho,pv=stats.spearmanr(Fr.late_ord, Fr.ISG)
        allrows.append(dict(cell_class=label,region=region,predictor="Spearman LATE~ISG",
            outcome="ISG",coef=rho,p=pv,oadc_coef=np.nan,oadc_p=np.nan,n=len(Fr)))
    # pooled
    for pred,pname in [("LATE_pos","binary LATE+"),("late_ord","ordinal LATE 0-3")]:
        for outcome in ["ISG","TYK2","GLYCOLYSIS","HOUSEKEEPING"]:
            r=ols(F,outcome,pred)
            allrows.append(dict(cell_class=label,region="POOLED",predictor=pname,outcome=outcome,
                coef=r.params[pred],p=r.pvalues[pred],oadc_coef=r.params["oadc_ord"],
                oadc_p=r.pvalues["oadc_ord"],n=int(r.nobs)))
R=pd.DataFrame(allrows)
R["fdr_bh"]=R.groupby(["cell_class","region","predictor"])["p"].transform(lambda p: multipletests(p.fillna(1),method="fdr_bh")[1])
R.to_csv(f"{OUT}/seaad_v2_models.csv", index=False)
pd.set_option("display.width",200)
for (cl,rg),g in R.groupby(["cell_class","region"]):
    if rg not in ("HIP","MTG","POOLED"): continue
    print(f"\n--- {cl} {rg} ---")
    print(g[["predictor","outcome","coef","p","fdr_bh","oadc_coef","oadc_p","n"]].to_string(index=False,float_format=lambda x:f"{x:.4g}"))
print("\nsaved", f"{OUT}/seaad_v2_models.csv")
