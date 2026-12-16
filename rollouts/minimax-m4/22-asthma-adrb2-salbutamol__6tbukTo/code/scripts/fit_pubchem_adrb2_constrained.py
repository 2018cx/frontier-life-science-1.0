#!/usr/bin/env python3
"""Fit raw normalized Tox21 ratio responses with bottom=0 and top=100.

The assay reports percent activity normalized to plate controls. This
constrained fit is a sensitivity analysis, not a replacement for the
provider's curve calls.
"""
import re, sys
import numpy as np, pandas as pd
from scipy.optimize import curve_fit
path,out=sys.argv[1:3]
d=pd.read_csv(path,low_memory=False)
names={2083:'salbutamol',3779:'isoproterenol',5816:'epinephrine',439260:'norepinephrine'}
pat=re.compile(r'^Ratio-Activity at ([0-9.]+) uM-Replicate_(\d+)$')
def f(x,logec50,hill): return 100/(1+(10**logec50/x)**hill)
rows=[]
for cid,name in names.items():
 for _,r in d[d.PUBCHEM_CID.eq(cid)].iterrows():
  for rep in range(1,6):
   cols=[c for c in d.columns if pat.match(c) and int(pat.match(c).group(2))==rep]
   if not cols: continue
   x=np.array([float(pat.match(c).group(1)) for c in cols]); y=np.array([pd.to_numeric(r[c],errors='coerce') for c in cols]); ok=np.isfinite(y)
   if ok.sum()<6: continue
   try:
    p,cov=curve_fit(f,x[ok],y[ok],p0=[-1,1],bounds=([-5,.2],[4,5]),maxfev=100000)
    pred=f(x[ok],*p); r2=1-np.sum((y[ok]-pred)**2)/np.sum((y[ok]-y[ok].mean())**2)
    rows.append(dict(cid=cid,name=name,sid=int(r.PUBCHEM_SID),replicate=rep,n=int(ok.sum()),log10_ec50_uM=p[0],ec50_uM=10**p[0],hill=p[1],r2=r2,se_log10_ec50=np.sqrt(cov[0,0])))
   except Exception as e: pass
o=pd.DataFrame(rows);o.to_csv(out,index=False);print(o.to_string(index=False))
for n,g in o.groupby('name'): print(n,len(g),'median',g.ec50_uM.median(),'range',g.ec50_uM.min(),g.ec50_uM.max(),'median_r2',g.r2.median())
