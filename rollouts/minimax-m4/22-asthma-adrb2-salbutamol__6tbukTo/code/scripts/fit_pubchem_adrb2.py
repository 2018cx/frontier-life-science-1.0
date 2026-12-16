#!/usr/bin/env python3
"""Fit four-parameter log-logistic curves to raw PubChem/Tox21 ratio readouts."""
import re, sys, json
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit

path, out = sys.argv[1:3]
d = pd.read_csv(path, low_memory=False)
names = {2083:'salbutamol',3779:'isoproterenol',5816:'epinephrine',439260:'norepinephrine'}
pat = re.compile(r'^Ratio-Activity at ([0-9.]+) uM-Replicate_(\d+)$')

def f(x, bottom, top, logec50, hill):
    return bottom + (top-bottom)/(1+(10**logec50/x)**hill)

rows=[]
for cid,name in names.items():
    x=d[d.PUBCHEM_CID.eq(cid)]
    for _,r in x.iterrows():
        for rep in sorted({int(pat.match(c).group(2)) for c in d.columns if pat.match(c)}):
            cols=[c for c in d.columns if pat.match(c) and int(pat.match(c).group(2))==rep]
            if not cols or r[cols].notna().sum()<6: continue
            conc=np.array([float(pat.match(c).group(1)) for c in cols])
            y=np.array([float(r[c]) if pd.notna(r[c]) else np.nan for c in cols])
            ok=np.isfinite(y)
            if ok.sum()<6: continue
            p0=[0, max(20,np.nanmax(y[ok])), np.log10(np.nanmedian(conc[ok])), 1]
            bounds=([-100,0,-5,0.2],[100,300,4,5])
            try:
                p,cov=curve_fit(f,conc[ok],y[ok],p0=p0,bounds=bounds,maxfev=100000)
                pred=f(conc[ok],*p)
                ssr=np.sum((y[ok]-pred)**2); sst=np.sum((y[ok]-np.mean(y[ok]))**2)
                r2=1-ssr/sst if sst else np.nan
                ec50=10**p[2]
                se_log=np.sqrt(cov[2,2]) if np.isfinite(cov[2,2]) else np.nan
            except Exception as e:
                p=[np.nan]*4; ec50=np.nan; r2=np.nan; se_log=np.nan
            rows.append(dict(cid=cid,name=name,sid=int(r.PUBCHEM_SID),replicate=rep,
                n=int(ok.sum()),bottom=p[0],top=p[1],log10_ec50_uM=p[2],ec50_uM=ec50,
                hill=p[3],r2=r2,se_log10_ec50=se_log,outcome=r.PUBCHEM_ACTIVITY_OUTCOME,
                max_response=np.nanmax(y[ok]),min_response=np.nanmin(y[ok])))
outdf=pd.DataFrame(rows)
outdf.to_csv(out,index=False)
print(outdf.to_string(index=False))
for name,g in outdf.groupby('name'):
    print(name,'n_curves',len(g),'median_EC50_uM',g.ec50_uM.median(),'min',g.ec50_uM.min(),'max',g.ec50_uM.max(),'median_R2',g.r2.median())
