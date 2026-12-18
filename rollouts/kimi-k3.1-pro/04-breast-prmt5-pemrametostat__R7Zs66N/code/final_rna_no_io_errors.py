import pandas as pd,numpy as np,pathlib,xml.etree.ElementTree as ET
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from scipy.stats import norm,ttest_ind
root=pathlib.Path('/app/analysis/geo')
counts=[];meta=[]
for p in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 d=pd.read_csv(p,sep='\t',names=['ID','unstranded','opposite_reverse','same_forward'],header=None).set_index('ID')
 sid=p.name.split('_')[0]
 cell='MCF7' if 'MCF-7' in p.name else 'T47D'
 condition='siPRMT5' if 'siPRMT5' in p.name else 'siNG'
 rep=int(p.name.split(condition)[1][1])
 counts.append(d.same_forward.rename(sid))
 meta.append({'sample':sid,'cell':cell,'condition':condition,'replicate':rep})
c=pd.concat(counts,axis=1);m=pd.DataFrame(meta).set_index('sample').loc[c.columns]
print('SHAPE',c.shape,'first',c.iloc[:8,0].to_string(),'fifth',c.iloc[4,:3].tolist());print('METADATA',m.to_string());print('TOTAL',c.sum().to_string())
print('PRMT5_COUNTS');print(c.loc[c.index.str.startswith(('NM_006109','NM_001039619','NM_001282953','NM_001282954','NM_001282955','NM_001282956'))].to_string())
for acc in c.index[c.index.str.startswith('NM_006109')]:
 cd=c.loc[acc].astype(float);nc=cd/cd.sum()*1e6
 for cell in ['MCF7','T47D']:
  a=m.query('cell==@cell and condition=="siNG"').index;b=m.query('cell==@cell and condition=="siPRMT5"').index
  print('KNOCKDOWN',acc,cell,'orig_ctrl_cpm',np.log2(c.loc[acc,a]/c.sum(a:=a)*1e6+1).to_dict() if False else ((c.loc[acc,a]/c.sum(axis=0)[a]*1e6)).to_dict(),'orig_PRMT_cpm',(c.loc[acc,b]/c.sum(axis=0)[b]*1e6).to_dict(),'log2fc',np.log2(((c.loc[acc,b]/c.sum(axis=0)[b]*1e6).mean())/((c.loc[acc,a]/c.sum(axis=0)[a]*1e6).mean())),'lcpm_ctrl',np.log2(c.loc[acc,a]/c.sum(axis=0)[a]*1e6+1).to_list(),'pert',np.log2(c.loc[acc,b]/c.sum(axis=0)[b]*1e6+1).to_list())
