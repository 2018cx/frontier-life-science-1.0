import pandas as pd,numpy as np
from scipy import stats
from sklearn.metrics import roc_auc_score,average_precision_score
p='/app/data/depmap/CRISPRGeneEffect.csv';h=pd.read_csv(p,nrows=0).columns;idx=h[0]
ess=pd.read_csv('/app/data/depmap/AchillesCommonEssentialControls.csv').Gene.tolist();non=pd.read_csv('/app/data/depmap/AchillesNonessentialControls.csv').Gene.tolist()
neighbors=['MIEN1','MIR4728','MED1','IKZF3','PIP4K2B','GRB7','RARA','TOP2A','IGFBP4','THRA','NR1D1','ERBB2']
use=set(ess+non+[g for g in h for gn in neighbors if g.startswith(gn+' (')])
d=pd.read_csv(p,index_col=0,usecols=lambda x:x==idx or x in set(use)|{idx})
print('SHAPE',d.shape,'essential_requested',len(ess),'found',len(set(ess)&set(d.columns)),'nonessential_requested',len(non),'found',len(set(non)&set(d.columns)))
for g in [x for x in h if x.startswith('ERBB2')]:
 print('ERBB2 column',g)
col=next(x for x in d if x.startswith('ERBB2 ('));d=d.rename(columns={col:'ERBB2'})
models=pd.read_csv('/app/data/depmap/Model.csv').set_index('ModelID')
d=d.join(models[['CellLineName','OncotreeLineage']]);br=d[d.OncotreeLineage=='Breast']
print('ALL_ERBB2',d.ERBB2.describe())
for label,ls in [('essential',[g for g in ess if g in d]),('nonessential',[g for g in non if g in d])]:
 long=d[ls].to_numpy().flatten();long=long[~np.isnan(long)]
 print(label,'N',len(ls),'N_effects',len(long),'mean',long.mean(),'median',np.median(long),'quantiles',np.quantile(long,[0,.05,.25,.5,.75,.95,1]))
 print(label,'Breast pooled','mean',br[ls].to_numpy().mean(),'median',np.nanmedian(br[ls].to_numpy()),'fractionLT-1',np.nanmean(br[ls].to_numpy()<-1),'fractionLT-.5',np.nanmean(br[ls].to_numpy()<-.5))
# Neighbor chr17q genes mostly co-amplified should not systematically mimic ERBB2 in high amp.
cols=[gn for gn in neighbors if any(g.startswith(gn+' (') for g in d)]
cnh='/app/data/depmap/OmicsAbsoluteCNGene.csv';ch=pd.read_csv(cnh,nrows=0).columns
cn=pd.read_csv(cnh,index_col=0,usecols=lambda x:x.startswith('ERBB2') if x!=ch[0] else True);cn.columns=['ERBB2_CN']
for g in cols:
 c=next(x for x in d if x.startswith(g+' ('))
 a=d[[c,'CellLineName','OncotreeLineage']].join(cn).dropna();a=a[a.OncotreeLineage=='Breast'];amp=a.ERBB2_CN>=8;l=a[amp][c];r=a[~amp][c]
 print('NEIGHBOR_TEST',g,'n_amp',len(l),'n_low',len(r),'medians',l.median(),r.median(),'MW_U',stats.mannwhitneyu(l,r),'spearmanA',stats.spearmanr(a.ERBB2_CN,a[c]))
# Residual specificity: copy corrected linear effect compare ERBB2 vs neighbors per high amp model.
cns=pd.read_csv(cnh,index_col=0,usecols=lambda x:x==ch[0] or x.startswith(tuple(g+' (' for g in neighbors)))
print('CN cols',cns.columns.tolist())
