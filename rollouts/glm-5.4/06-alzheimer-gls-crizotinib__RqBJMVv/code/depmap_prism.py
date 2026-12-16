# DepMap PRISM Repurposing Public 24Q2 (extended primary screen, single dose): crizotinib sensitivity vs CRISPR gene effect (DepMap 24Q2)
import pandas as pd, numpy as np
from scipy import stats
D=pd.read_csv('/app/data/raw/depmap/46630984',index_col=0)
ridx=[r for r in D.index if 'BRD-K78431006' in r]; print('crizotinib rows:',ridx)
sens=D.loc[ridx].mean(0).dropna(); print('cell lines with crizotinib data:',len(sens),'| LFC quantiles:',sens.quantile([0.05,0.5,0.95]).round(2).tolist())
GE=pd.read_csv('/app/data/raw/depmap/46489063',index_col=0).T   # file is cell lines x genes -> transpose to genes x cell lines
GE.index=[g.split(' (')[0] for g in GE.index]
common=sens.index.intersection(GE.columns); x=sens[common].values; G=GE[common]; print('cell lines in both:',len(common))
rho=G.apply(axis=1,func=lambda v: stats.spearmanr(x,v.values.astype(float),nan_policy='omit')[0] if v.notna().sum()>50 else np.nan)
out=pd.DataFrame({'rho_sens_vs_dep':rho}).sort_values('rho_sens_vs_dep').dropna(); out['rank_from_most_negative']=np.arange(1,len(out)+1)
sel=[g for g in ['GLS','GLS2','GLUL','SLC1A5','SLC7A11','ALK','MET','ROS1','AXL','TYRO3','MERTK','SRC','GSK3B','CDK4','CDK6','KRAS','MYC'] if g in out.index]
for g in sel: out.loc[g,'p']=stats.spearmanr(x,G.loc[g].values.astype(float),nan_policy='omit')[1]
pd.set_option('display.width',200); print(out.loc[sel].round(4).to_string())
print('GLS percentile (0 = the gene whose dependency best predicts crizotinib sensitivity):',round(100*(out.loc['GLS','rank_from_most_negative']-1)/len(out),2),'% of',len(out),'genes')
print('top 12 genes whose dependency predicts crizotinib sensitivity:'); print(out.head(12).round(3).to_string())
out.to_csv('/app/analysis/tables/depmap_crizotinib_vs_gene_dependency.csv')
