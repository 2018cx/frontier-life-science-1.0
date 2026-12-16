#!/usr/bin/env python3
"""Independently fit raw NCGC qHTS concentration-response rows for migalastat."""
import re, json, numpy as np, pandas as pd
from scipy.optimize import curve_fit
OUT='/app/analysis/results'

def load(aid):
    return pd.read_csv(f'/app/analysis/raw/pubchem_aid_{aid}.csv.gz',skiprows=[1,2,3],low_memory=False)

def hill(x,bottom,top,log_ic50,slope):
    return bottom+(top-bottom)/(1+(x/(10**log_ic50))**slope)

def extract(row):
    xs=[]; ys=[]
    for c in row.index:
        m=re.match(r'Activity at ([0-9.eE+-]+) uM$',c)
        if m and pd.notna(row[c]):
            xs.append(float(m.group(1))); ys.append(float(row[c]))
    return np.array(xs),np.array(ys)

summary=[]; curves=[]
for aid,target in [(1467,'human GLA qHTS, pH 4.5'),(2590,'human GBA1 N370S qHTS confirmation'),(2671,'human GBA1 N370S qHTS hit validation')]:
    d=load(aid); row=d[d.PUBCHEM_CID==176077].iloc[0]
    x,y=extract(row)
    for a,b in zip(x,y): curves.append(dict(aid=aid,target=target,concentration_uM=a,response_percent=b))
    # Full four-parameter fit in log10 IC50 space. Bounds keep parameters finite.
    p0=[min(y),max(y),np.log10(np.median(x)),1.0]
    bounds=([-150,-50,np.log10(min(x)/100),0.2],[50,150,np.log10(max(x)*100),8.0])
    try:
        popt,pcov=curve_fit(hill,x,y,p0=p0,bounds=bounds,maxfev=200000)
        pred=hill(x,*popt); r2=1-np.sum((y-pred)**2)/np.sum((y-y.mean())**2)
        se=np.sqrt(np.diag(pcov)); ci=(10**(popt[2]-1.96*se[2]),10**(popt[2]+1.96*se[2]))
        fit=dict(aid=aid,target=target,n_points=len(x),min_concentration_uM=x.min(),max_concentration_uM=x.max(),
                 bottom=popt[0],top=popt[1],ic50_uM=10**popt[2],ic50_ci95_low_uM=ci[0],ic50_ci95_high_uM=ci[1],
                 hill_slope=popt[3],r2=r2,pubchem_outcome=row.PUBCHEM_ACTIVITY_OUTCOME,
                 pubchem_curve_description=row.Curve_Description,pubchem_reported_potency_uM=row.Potency,
                 pubchem_reported_r2=row.Fit_R2,fit_success=True,
                 bottom_at_bound=bool(abs(popt[0]-bounds[0][0])<1e-6),
                 ic50_ci95_fold=ci[1]/ci[0],
                 identifiable=bool(abs(popt[0]-bounds[0][0])>=1e-6 and ci[1]/ci[0]<100))
    except Exception as e:
        fit=dict(aid=aid,target=target,n_points=len(x),fit_success=False,error=repr(e))
    summary.append(fit)
pd.DataFrame(curves).to_csv(f'{OUT}/pubchem_qhts_migalastat_raw_points.tsv',sep='\t',index=False)
pd.DataFrame(summary).to_csv(f'{OUT}/pubchem_qhts_migalastat_fits.tsv',sep='\t',index=False)
print(pd.DataFrame(summary).to_string(index=False))
print('\nAID1467 raw points')
print(pd.DataFrame(curves).query('aid==1467').to_string(index=False))
print('\nAID2590/2671 identity check')
a=load(2590); b=load(2671)
cols=[c for c in a.columns if c.startswith('Activity at')]
ra=a[a.PUBCHEM_CID==176077].iloc[0][cols].astype(float).to_numpy()
rb=b[b.PUBCHEM_CID==176077].iloc[0][cols].astype(float).to_numpy()
print('identical response vectors',bool(np.allclose(ra,rb,equal_nan=True)),'n',len(ra))
