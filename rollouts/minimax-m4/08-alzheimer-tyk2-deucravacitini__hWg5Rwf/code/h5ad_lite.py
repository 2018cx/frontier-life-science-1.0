"""Minimal AnnData h5ad reader for SEA-AD pseudobulk objects (dense X, categorical obs)."""
import h5py, numpy as np, pandas as pd

def _str(x):
    if isinstance(x,(bytes,np.bytes_)): return x.decode('utf-8')
    return x

def read_obs(f):
    g=f['obs']; out={}
    for k in g.keys():
        if k.startswith('_'): continue
        v=g[k]
        if isinstance(v,h5py.Group) and 'categories' in v and 'codes' in v:
            cats=[_str(x) for x in v['categories'][:]]
            codes=v['codes'][:]
            vals=np.array([cats[c] if c>=0 else None for c in codes],dtype=object)
            out[k]=vals
        elif isinstance(v,h5py.Dataset):
            arr=v[:]
            if arr.dtype.kind in 'SO':
                arr=np.array([_str(x) for x in arr],dtype=object)
            out[k]=arr
    idx=g['_index'][:] if '_index' in g else None
    if idx is not None: out['_index']=np.array([_str(x) for x in idx],dtype=object)
    return pd.DataFrame(out)

def read_var(f):
    g=f['var']; out={}
    for k in g.keys():
        if k.startswith('_'): continue
        v=g[k]
        if isinstance(v,h5py.Group) and 'categories' in v and 'codes' in v:
            cats=[_str(x) for x in v['categories'][:]]; codes=v['codes'][:]
            out[k]=np.array([cats[c] if c>=0 else None for c in codes],dtype=object)
        elif isinstance(v,h5py.Dataset):
            arr=v[:]
            if arr.dtype.kind in 'SO': arr=np.array([_str(x) for x in arr],dtype=object)
            out[k]=arr
    idx=g['index'][:];out['_index']=np.array([_str(x) for x in idx],dtype=object)
    return pd.DataFrame(out)

def read_h5ad(path, x=True):
    f=h5py.File(path,'r');obs=read_obs(f);var=read_var(f)
    X=f['X'][:] if x else None
    return X,obs,var,f
