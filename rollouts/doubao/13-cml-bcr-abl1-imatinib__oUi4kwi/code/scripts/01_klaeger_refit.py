"""Refit imatinib kinobead competition curves (PRIDE PXD005336) from 9-point relative intensities.
Zero LFQ = missing value, treated as NaN. All EC50s below are independently re-derived here."""
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import spearmanr

SRC="/app/analysis/data/klaeger/Imatinib_supplement_final.csv"
DOSES=[3,10,30,100,300,1000,3000,30000]
df=pd.read_csv(SRC)
dose_cols=[f"Relative Intensity {d} nM" for d in DOSES]
df[dose_cols]=df[dose_cols].replace(0,np.nan)

def log4pl(x, bottom, top, logec50, hill):
    return bottom+(top-bottom)/(1.0+np.exp(hill*(np.log(x)-logec50)))

def fit_row(vals):
    x=np.array(DOSES,float); y=np.array(vals,float)
    m=~np.isnan(y); x,y=x[m],y[m]
    if len(x)<5: return None
    p0=[max(y.min(),0.0),1.0,np.log(1000.0),-0.8]
    try:
        popt,_=curve_fit(log4pl,x,y,p0=p0,
                        bounds=([-0.5,0.2,np.log(1.0),-4.0],[1.5,2.5,np.log(1e5),0.05]),
                        maxfev=200000)
        pred=log4pl(x,*popt)
        ss_res=((y-pred)**2).sum(); ss_tot=((y-y.mean())**2).sum()
        r2=1-ss_res/ss_tot if ss_tot>0 else np.nan
        return dict(ec50=float(np.exp(popt[2])),hill=float(popt[3]),r2=float(r2),
                    y_at_1uM=float(dict(zip(DOSES,vals))[1000]),
                    min_y=float(np.nanmin(y)),npts=len(x))
    except Exception:
        return None

rows=[]
for _,r in df.iterrows():
    res=fit_row(r[dose_cols].values.astype(float))
    if res is None: continue
    res.update(gene=r["Gene Name"], their_EC50=r["EC50"], their_appKd=r["Apparent Kd"],
               their_class=r["Target Classification"])
    rows.append(res)
out=pd.DataFrame(rows)
out.to_csv("/app/analysis/output/klaeger_refit_all.csv",index=False)

hc=out[out.their_class=="High confidence"].sort_values("ec50")
lc=out[out.their_class=="Low confidence"].sort_values("ec50")
pd.set_option("display.width",200)
print("=== High-confidence imatinib targets (deposited call), my independent 4PL EC50 ===")
print(hc[["gene","ec50","hill","r2","y_at_1uM","their_appKd","their_EC50"]].to_string(index=False,
      float_format=lambda v:f"{v:.3f}"))
print("\n=== Low confidence ===")
print(lc[["gene","ec50","r2","their_appKd"]].to_string(index=False,float_format=lambda v:f"{v:.3f}"))

ok=out[(out.r2>0.8)&np.isfinite(out.their_EC50)&(out.their_EC50>0)]
rho=spearmanr(np.log(ok.ec50),np.log(ok.their_EC50))
print(f"\n[pipeline validation] Spearman(my logEC50, deposited logEC50) n={len(ok)}: rho={rho.statistic:.3f}, p={rho.pvalue:.2e}")

abl=out[out.gene=="ABL1"].iloc[0]
print(f"\nABL1  : my EC50={abl.ec50:.1f} nM  hill={abl.hill:.2f}  R2={abl.r2:.3f} | deposited EC50={abl.their_EC50:.1f} nM, appKd={abl.their_appKd:.1f} nM")
for g in ["ABL2","DDR1","DDR2","KIT","PDGFRA","PDGFRB","SRC","EGFR","NQO2","BCR"]:
    rr=out[out.gene==g]
    if len(rr):
        r=rr.iloc[0]
        print(f"{g:7s}: my EC50={r.ec50:9.1f} nM  R2={r.r2:.2f}  y@1uM={r.y_at_1uM if np.isfinite(r.y_at_1uM) else float('nan'):.2f}  class={r.their_class}")

# kinome-wide selectivity, missing-aware
measured=out.dropna(subset=["y_at_1uM"])
strong=measured[measured.y_at_1uM<=0.5]
print(f"\nproteins with usable curves: {len(out)} of {df['Gene Name'].nunique()}")
print(f"median normalized intensity at 1 uM across panel: {measured.y_at_1uM.median():.3f}")
print(f"proteins competed >=50% at 1 uM (non-missing): {len(strong)}")
print("ABL1 percentile (fraction of panel with weaker response than ABL1 at 1uM):",
      round(float((measured.y_at_1uM>abl.y_at_1uM).mean())*100,1))
print("high-confidence count:", (out.their_class=='High confidence').sum(),
      "| low:", (out.their_class=='Low confidence').sum(),
      "| no binding:", (out.their_class=='No binding').sum())
