# Statistical tests for CTSS correlation across data layers with exact traceable output
import pandas as pd,numpy as np,gzip,re
from scipy import stats
D='/app/data/geo/';O='/app/analysis/out/'
# GSE254844: group differences robust to pseudoreplicates? labels include patient Broad columns. Inspect columns and sample mapping; group analysis already.
# Bulk GSE114007: CTSS associations in OA (n=20), normalize per-sample CPM-like counts and report Spearman + BH across prespecified marker panel
x=pd.read_excel(D+'GSE114007_raw_counts.xlsx',sheet_name=None)
A=x['OA'].set_index('symbol').iloc[:,:20]; N=x['Normal'].set_index('symbol').iloc[:,:18]
for df in [A,N]:
 # CPM then log2
 df[:]=np.log2(df.div(df.sum(0),axis=1)*1e6+1)
markers=['MMP13','MMP3','ADAMTS5','COL2A1','ACAN','SOX9','PRG4','COMP','COL1A1','COL10A1','RUNX2','IL1B','PTGS2','PTGS2','CD68','PTPRC','IL6','GPX4']
markers=list(dict.fromkeys(markers));rows=[]
for g in markers:
 if g in A.index:
  s=stats.spearmanr(A.loc['CTSS'],A.loc[g]);rows.append([g,s.statistic,s.pvalue])
r=pd.DataFrame(rows,columns=['marker','rho','p']);r['FDR']=stats.false_discovery_control(r.p);print('GSE114007 OA n=20: CTSS correlations\n',r.to_string(index=False))
# GSE104782 residuals: adjusted cluster+donor, use OLS FWL residual and exact Spearman + BH
m=pd.read_excel(D+'GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx')
z=pd.read_csv(D+'GSE104782_allcells_UMI_count.txt.gz',sep='\t',index_col=0)
Y=pd.read_csv(D+'GSE104782_allcells_UMI_count.txt.gz',sep='\t',index_col=0)
norm=np.log1p(Y.div(Y.sum(0),axis=1)*1e4).T
meta=m.set_index('Cell').loc[norm.index]; norm=norm.join(meta[['Cluster']]);norm['donor']=norm.index.str.split('_').str[0]
# regress out cluster+donor by OLS one-hot
import statsmodels.api as sm
X=pd.get_dummies(norm[['Cluster','donor']],columns=['Cluster','donor'],drop_first=True,dtype=float);X=sm.add_constant(X)
genes=['CTSS']+[g for g in markers if g in norm]
R={g:sm.OLS(norm[g].values,X).fit().resid for g in genes}
rows=[]
for g in markers:
 if g in R:
  s=stats.spearmanr(R['CTSS'],R[g]);rows.append([g,s.statistic,s.pvalue])
r2=pd.DataFrame(rows,columns=['marker','rho','p']);r2['FDR']=stats.false_discovery_control(r2.p);print('\nGSE104782 adjusted (donor+cluster) CTSS correlations\n',r2.to_string(index=False))
