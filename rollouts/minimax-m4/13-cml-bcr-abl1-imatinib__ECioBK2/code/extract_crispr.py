import sys, time, resource
sys.path.insert(0,'/app/analysis')
import rda_stream as R, numpy as np, pandas as pd
t0=time.time()
d=R.load("/app/analysis/depmap/crispr_22Q2.rda")
obj=list(d.values())[0]
print("loaded in %.1fs"%(time.time()-t0), "peakRSS %.2f GB"%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6))
print("attrs:", list(obj.attrs.keys()))
cols=R.df_columns(obj)
print("cols:", list(cols.keys()))
def col2np(c):
    v=c.value
    if isinstance(v,R.CharTable): return v.to_numpy()
    if isinstance(v,np.ndarray): return v
    raise TypeError(type(v))
out={}
for k,v in cols.items():
    arr=col2np(v)
    out[k]=arr
    print(k, arr.dtype, arr.shape, arr[:3])
df=pd.DataFrame(out)
print(df.head())
print("n unique genes:", df.iloc[:,1].nunique(), "n lines:", df.iloc[:,0].nunique())
df.to_parquet("/app/analysis/depmap/crispr_22Q2_long.parquet")
print("saved. total %.1fs peakRSS %.2f GB"%(time.time()-t0, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6))
