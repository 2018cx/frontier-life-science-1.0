#!/usr/bin/env python3
import glob,os,warnings
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
base='/app/data/raw/geo/GSE125076_raw'
files=sorted(glob.glob(base+'/*.txt.gz'))
frames=[];sample_groups={}
for p in files:
    fn=os.path.basename(p); s=fn.split('_')[0]
    sample_groups[s]='post_surgery_24h' if 'AM_PSP' in fn else 'naive_sham'
    frames.append(pd.read_csv(p,sep='\t',header=None,names=['gene',s]))
counts=frames[0]
for d in frames[1:]:counts=counts.merge(d,on='gene',how='outer')
counts=counts.fillna(0).set_index('gene')
lib=counts.sum(axis=0); cpm=counts.div(lib,axis=1)*1e6; logcpm=np.log2(cpm+1)
naive=[c for c in counts.columns if sample_groups[c]=='naive_sham']
post=[c for c in counts.columns if sample_groups[c]=='post_surgery_24h']
X=logcpm[naive].T.to_numpy(float); Y=logcpm[post].T.to_numpy(float)
t,p=stats.ttest_ind(Y,X,axis=0,equal_var=True)
res=pd.DataFrame({'gene':counts.index,'mean_log2cpm_naive':X.mean(axis=0),'mean_log2cpm_post':Y.mean(axis=0),'log2FC_post_vs_naive':Y.mean(axis=0)-X.mean(axis=0),'t_stat':t,'t_p':p,'total_counts':counts.sum(axis=1).to_numpy()})
res['BH_all']=multipletests(res.t_p.fillna(1),method='fdr_bh')[1]
res=res.sort_values('t_p')
for c,x in zip(naive,X):res[f'log2cpm_{c}']=x
for c,y in zip(post,Y):res[f'log2cpm_{c}']=y
os.makedirs('/app/analysis/tables',exist_ok=True)
res.to_csv('/app/analysis/tables/GSE125076_drg_results.csv',index=False)
print('samples',counts.shape,'library_sizes',lib.to_dict())
print('groups',sample_groups)
sel=res[res.gene.str.upper().isin(['PTGS1','PTGS2','PTGES','PTGES2','PTGES3','HPGD','PTGER1','PTGER2','PTGER3','PTGER4','PTGFR','PTGIR','TBXA2R','AKR1B1','AKR1C3','SLCO2A1'])]
print(sel[['gene','mean_log2cpm_naive','mean_log2cpm_post','log2FC_post_vs_naive','t_p','BH_all']].to_string(index=False))
print('n FDR<0.1',int((res.BH_all<.1).sum()),'n nominal p<.05',int((res.t_p<.05).sum()))
print('top 15')
print(res[['gene','log2FC_post_vs_naive','t_p','BH_all']].head(15).to_string(index=False))
