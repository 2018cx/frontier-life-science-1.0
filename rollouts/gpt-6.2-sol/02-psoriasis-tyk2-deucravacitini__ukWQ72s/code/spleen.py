import pandas as pd, numpy as np, itertools
from scipy.stats import spearmanr
raw=pd.read_csv('GSM7991643_raw_data_matrix_inhibitors.txt.gz',sep='\t',index_col=0);raw=raw.rename(index=lambda v:v.strip("'"),columns=lambda v:v.strip("'"));
assert raw.index.is_unique
x=raw.loc[(raw>0).all(1)]; sf=x.div(np.exp(np.log(x).mean(1)),axis=0).median(); print('shape',raw.shape,'libraries',raw.sum().to_dict(),'size factors',sf.round(3).to_dict());
groups={k:[s for s in raw if s.startswith('S_'+k)] for k in 'BTRF'}
# Prespecify canonical interferon-response and housekeeping panels; no claim of pathway exclusivity.
labels={'IFN-response':['Stat1','Irf1','Irf7','Isg15','Ifit1','Ifit2','Ifit3','Oas1a','Oas2','Mx1','Cxcl9','Cxcl10','Socs1','Usp18'],'housekeeping':['Actb','Gapdh','Hprt','Rplp0','Tbp','Ppia','Ywhaz','B2m'],'myeloid':['Lyz2','Itgam','Csf1r','Adgre1','Ly6c2'],'T-cell':['Cd3d','Cd3e','Trac','Cd4','Cd8a']};labels['housekeeping'].remove('B2m')
for method,fac in [('median_ratio',sf),('CPM',raw.sum()/1e6)]:
 log=np.log2(raw.div(fac)+1); baseline=log[groups['B']].mean(1); dd=log.sub(baseline,axis=0)
 for panel,genes in labels.items():
  used=dd.index.intersection(genes); out=dd.loc[used].median(); print(method,panel,len(used),[f'{k} '+','.join(f'{out[s]:.2f}' for s in groups[k]) for k in groups]);
  print('group medians',{k:round(out[ss].median(),3) for k,ss in groups.items()})
 if method=='median_ratio':
  print('IFN per gene mean contrast'); print(pd.DataFrame({k:dd.loc[labels['IFN-response'],ss].mean(1) for k,ss in groups.items()}).round(2).to_string());
  fc=pd.DataFrame({k:dd[ss].mean(1) for k,ss in groups.items() if k!='B'}); subset=raw.mean(1)>=20; print('FC spearman (shared baseline induces dependence)',fc.loc[subset].corr(method='spearman').round(3).to_string());
  dd.to_csv('tables/spleen_sample_log2_changes.tsv.gz',sep='\t')
