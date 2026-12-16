# Build gene x sample matrices (expected_count, TPM) from Allen Aging/Dementia/TBI per-sample gene-level files
import pandas as pd, numpy as np, glob, os, json
man=pd.read_csv('/app/data/raw/allen_fpkm/manifest.csv')
cnts={}; tpms={}
for pid in man.rnaseq_profile_id.astype(int):
    fn=f'/app/data/raw/allen_fpkm/{pid}.csv'
    if not os.path.exists(fn) or os.path.getsize(fn)<1000: print('missing',pid); continue
    d=pd.read_csv(fn,sep='\t',usecols=['gene_id','expected_count','TPM'])
    d=d.groupby('gene_id',sort=True).sum()   # sum transcripts per gene
    cnts[pid]=d.expected_count; tpms[pid]=d.TPM
C=pd.DataFrame(cnts); T=pd.DataFrame(tpms)
print(C.shape)
C.to_pickle('/app/data/raw/allen_counts.pkl'); T.to_pickle('/app/data/raw/allen_tpm.pkl')
man.to_csv('/app/analysis/tables/allen_manifest.csv',index=False)
print('samples',C.shape[1],'donors',man.donor_id.nunique(), 'median total counts', C.sum().median())
