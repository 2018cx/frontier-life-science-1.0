import gzip, sys
import pandas as pd, numpy as np
from scipy.stats import norm
sys.path.insert(0,'/app/analysis/gwas')
from importlib import import_module
spec=import_module('01_extract_windows') if False else None
# reuse window dict by exec
ns={}; exec(open('/app/analysis/gwas/01_extract_windows.py').read().split("def stream_finngen")[0], ns)
WINDOWS=ns['WINDOWS']
pieces=[]
with gzip.open('/app/data/raw/GCST90000016.h.tsv.gz','rt') as f:
    for chunk in pd.read_csv(f,sep='\t',chunksize=500000,dtype={'chromosome':str}):
        for name,(c,lo,hi) in WINDOWS.items():
            m=chunk[(chunk.chromosome==c)&(chunk.base_pair_location>=lo)&(chunk.base_pair_location<=hi)].copy()
            if len(m): m['locus']=name; pieces.append(m)
df=pd.concat(pieces,ignore_index=True)
df['beta']=np.log(pd.to_numeric(df.odds_ratio,errors='coerce'))
z=norm.isf(pd.to_numeric(df.p_value,errors='coerce')/2)
df['se']=np.abs(df.beta)/np.abs(z)
df.to_csv('/app/analysis/gwas/me_windows.tsv',sep='\t',index=False)
print(df.groupby('locus').size())
print('total',len(df),'| SE derived for',df.se.notna().sum())
