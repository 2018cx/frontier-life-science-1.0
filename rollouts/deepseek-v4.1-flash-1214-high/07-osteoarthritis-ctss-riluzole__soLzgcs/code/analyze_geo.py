import gzip, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pathlib import Path
D=Path('/app/data/geo'); O=Path('/app/analysis/out'); O.mkdir(exist_ok=True,parents=True)
focus=['CTSS','CTSB','CTSD','CTSK','LGMN','ACP5','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','IL6','TNF','PTGS2','NOS2','AKT1','SLC7A11','GPX4']
# GSE104782: 160 cells x 10 OA donors, 4480 genes
meta=pd.read_excel(D/'GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx')
count=pd.read_csv(D/'GSE104782_allcells_UMI_count.txt.gz',sep='\t',index_col=0)
print('GSE104782',count.shape,meta.Cluster.value_counts().to_dict())
print('CTSS present', 'CTSS' in count.index)
# normalize log1p CP10k and score
lib=count.sum(0)
norm=np.log1p(count.div(lib,axis=1)*1e4)
sc=norm.loc[[g for g in focus if g in norm.index]].T.join(meta.set_index('Cell')[['Cluster']])
print('\nCTSS by GSE104782 cluster: n, cells>0, mean, median, pct expressed')
summ=[]
for c,d in sc.groupby('Cluster'):
 x=d.CTSS; summ.append([c,len(d),(x>0).sum(),100*(x>0).mean(),x.mean(),x.median()])
print(pd.DataFrame(summ,columns=['cluster','n','n_pos','pct_pos','mean_lognorm','median_lognorm']).sort_values('mean_lognorm',ascending=False).to_string(index=False))
print('\nMarker/catabolic means by cluster')
print(sc.groupby('Cluster')[focus].mean().round(2).sort_values('CTSS',ascending=False).to_string())
print('\nCTSS within-cluster patient-adjusted linear model (cluster + donor):')
sc['donor']=sc.index.str.split('_').str[0]
import statsmodels.formula.api as smf
m=smf.ols('CTSS ~ C(Cluster, Treatment(reference="HomC")) + C(donor)',data=sc).fit()
for k,v in m.params.items():
 if 'Cluster' in k: print(k,round(v,3),'p=',f'{m.pvalues[k]:.3g}')
# correlations cells
print('\nGSE104782 Spearman CTSS vs marker (cells)')
for g in ['MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','IL1B','PRG4','COMP','COL10A1','RUNX2']:
 if g in sc: print(g,round(stats.spearmanr(sc.CTSS,sc[g]).statistic,3),f'p={stats.spearmanr(sc.CTSS,sc[g]).pvalue:.2g}')
