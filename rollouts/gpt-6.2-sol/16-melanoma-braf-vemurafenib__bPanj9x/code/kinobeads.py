from pathlib import Path
import re
import numpy as np,pandas as pd
from scipy.optimize import least_squares
r=Path('/app/data/raw'); out=Path('/app/analysis/tables');i=r/'kinobeads_vem_measurements.csv';
x=pd.read_csv(i,usecols=lambda c:c in ['Drug','Lysate','Beads','Gene Name'] or c.startswith('Relative Intensity ')); col=[c for c in x if c.startswith('Relative Intensity ')]; concentrations=np.array([float(re.search(r'(\d+) nM',k).group(1)) if ' nM' in k else 0 for k in col]);
assert len(col)==9
print('source rows',len(x),'bead and lysate settings',x.groupby(['Lysate','Beads']).size().to_dict()); z=x[x['Gene Name'].isin(['BRAF','RAF1','ARAF','ZAK','AAK1'])].copy(); z.to_csv(out/'vemurafenib_kinobead_measurements.csv',index=False)
def pred(a,c):
 bottom,logc,slope=a; return bottom+(1-bottom)/(1+(c/10**logc)**slope)
for _,row in z.iterrows():
 v=row[col].to_numpy(dtype=float); ok=np.isfinite(v); c=concentrations[ok];v=v[ok]
 samples=[('all points',c,v),('positive intensities only',c[v>0],v[v>0])]
 print(row['Gene Name'], 'ratios',row[col].round(4).tolist())
 for k,cc,vv in samples:
  opt=least_squares(lambda a: pred(a,cc)-vv,x0=[.02,3,1],bounds=([0,-2,.15],[1,7,5])); resid=np.sum(opt.fun**2);null=np.sum((vv-1)**2); print(k,'bottom, midpoint nM, slope',np.round([opt.x[0],10**opt.x[1],opt.x[2]],4).tolist(),'RSS / flat vehicle RSS',round(resid,4),round(null,4))
