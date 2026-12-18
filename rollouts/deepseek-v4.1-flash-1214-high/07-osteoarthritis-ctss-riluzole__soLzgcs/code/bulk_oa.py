import pandas as pd,gzip,numpy as np
from scipy import stats
from pathlib import Path
D=Path('/app/data/geo'); O=Path('/app/analysis/out')
genes=['CTSS','CTSB','CTSD','CTSK','LGMN','ACP5','MMP13','MMP3','ADAMTS4','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','IL6','PTGS2','NOS2','AKT1','SLC7A11','GPX4','HIF1A','VEGFA','CD68','CD14','PTPRC']
# GSE114007 raw counts 10 normals + 20 OA
x=pd.read_excel(D/'GSE114007_raw_counts.xlsx',sheet_name=None)
N=x['Normal'].set_index('symbol').iloc[:,:18]; A=x['OA'].set_index('symbol').iloc[:,:20] # drop extra cols per printout
print('GSE114007',N.shape,A.shape,list(N.columns),list(A.columns))
res=[]
for g in genes:
 if g in N.index and g in A.index:
  n=N.loc[g].astype(float).values; a=A.loc[g].astype(float).values
  u,p=stats.mannwhitneyu(a,n); d=(a.mean()-n.mean())/(np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(n)-1)*n.var(ddof=1))/(len(a)+len(n)-2)) or 1)
  res.append([g,len(n),len(a),n.mean(),a.mean(),d,u,p])
r=pd.DataFrame(res,columns=['gene','n_N','n_OA','mean_N_CPM','mean_OA_CPM','Cohen_d','MWU','p']);r['FDR']=stats.false_discovery_control(r.p) if hasattr(stats,'false_discovery_control') else __import__('statsmodels').stats.multitest.multipletests(r.p,method='fdr_bh')[1]
print(r.to_string(index=False,float_format=lambda x:f'{x:.3g}'))
r.to_csv(O/'GSE114007_ctss_markers.csv',index=False)
# sample-level correlations CTSS vs catabolic markers in OA and combined
allc=pd.concat([N,A],axis=1)
print('\nGSE114007 Spearman across samples (OA only):')
for g in ['MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL10A1','RUNX2','IL1B','PTGS2','CD68']:
 if g in A.index:
  z=stats.spearmanr(A.loc['CTSS'],A.loc[g]);print(g,round(z.statistic,3),f'p={z.pvalue:.3g}')
