import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu,spearmanr,ttest_ind
from statsmodels.stats.multitest import multipletests
meta=pd.read_csv('analysis/data/UCSC_GSE135893_meta.tsv',sep='\t')
genes=['TNIK','COL1A1','COL3A1','ACTA2','CTHRC1','POSTN','FAP','PDGFRA','THY1','MKI67','MAP4K4','TAOK1','TAOK2','TAOK3','MAP4K1','MAP4K2','MAP4K3','MAP4K5']
x=pd.DataFrame({g:np.load('analysis/data/GSE135893_'+g+'_raw_counts.npy') for g in genes},index=meta.Cell)
x.to_csv('analysis/results/GSE135893_raw_counts_selected.csv.gz',compression='gzip')
cpm=np.log2(1+x.div(meta.nCount_RNA.to_numpy(),axis=0)*1e6)
keep=np.where(meta.population.to_numpy()=='Mesenchymal')[0]
for ct in sorted(meta.loc[keep,'celltype'].unique()):
 p=np.where((meta.population.to_numpy()=='Mesenchymal') & (meta.celltype.to_numpy()==ct))[0]
 print(ct,'cells',len(p),'TNIKmean',cpm.TNIK.iloc[p].mean(),'detection',np.mean(x.TNIK.iloc[p]>0),'CTHRC1mean',cpm.CTHRC1.iloc[p].mean())
subsets={'all_stromal':(meta.population=='Mesenchymal'),'fibroblasts':(meta.celltype=='Fibroblasts'),'activated_fibroblasts':(meta.celltype=='Myofibroblasts'),'HAS1hi':(meta.celltype=='HAS1 High Fibroblasts'),'special_fibroblasts':(meta.celltype.isin(['Fibroblasts','Myofibroblasts','HAS1 High Fibroblasts','PLIN2+ Fibroblasts'])),'epithelial':(meta.population=='Epithelial'),'immune':(meta.population=='Immune'),'endothelial':(meta.population=='Endothelial')}
pseud=[]
for subset,mask in subsets.items():
 m=meta[mask].copy(); z=x.loc[meta.loc[mask,'Cell']]
 m['donor']=m['Sample_Name']
 for group,gb in m.groupby(['donor','Diagnosis']):
  lib=z.loc[gb.Cell].sum().to_numpy()
  rec=dict(zip(['donor','Diagnosis'],group));rec['subset']=subset;rec['n_cells']=len(gb)
  for i,g in enumerate(x.columns):
   rec[g+'_CP1e6']=lib[i]/lib.sum()*1e6 if lib.sum()>0 else np.nan
   rec[g+'_det']=(z.loc[gb.Cell,g]>0).mean()
   rec[g+'_depth']=gb.nCount_RNA.mean()
  pseud.append(rec)
p=pd.DataFrame(pseud);p.to_csv('analysis/results/GSE135893_donor_pseudobulk.csv',index=False)
p=p[(p.n_cells>=20)&(p.Diagnosis.isin(['IPF','Control']))]
print('donors usable',p.groupby(['subset','Diagnosis']).donor.nunique())
res=[]
for subset,df in p.groupby('subset'):
 a=df[df.Diagnosis=='IPF'];b=df[df.Diagnosis=='Control']
 for g in x.columns:
  l=g+'_CP1e6';A=l+'_log2';a=a.copy();b=b.copy();a[A]=np.log2(1+a[l]);b[A]=np.log2(1+b[l]);e=a[A].mean()-b[A].mean()
  res.append({'subset':subset,'gene':g,'IPF_n':len(a),'control_n':len(b),'IPF_mean_logCP1Mplus1':a[A].mean(),'control_mean_logCP1Mplus1':b[A].mean(),'difference':e,'MW_p':mannwhitneyu(a[l],b[l],alternative='two-sided').pvalue,'det_IPF':a[g+'_det'].mean(),'det_control':b[g+'_det'].mean(),'det_MW_p':mannwhitneyu(a[g+'_det'],b[g+'_det']).pvalue})
r=pd.DataFrame(res)
for sub in r['subset'].unique():r.loc[r['subset']==sub,'BH_q']=multipletests(r.loc[r['subset']==sub,'MW_p'],method='fdr_bh')[1]
r.to_csv('analysis/results/GSE135893_donor_statistics.csv',index=False)
print('TARGET\n',r[r.gene=='TNIK'].to_string(index=False))
print('ACTIVATION positive controls\n',r[(r['subset']=='special_fibroblasts')&(r.gene.isin(['TNIK','COL1A1','COL3A1','ACTA2','CTHRC1','POSTN','FAP','MKI67']))].to_string(index=False))
print('OTHER\n',r[(r['subset']=='special_fibroblasts')&(r.gene.str.startswith(('TAOK','MAP4K','THY')))].to_string(index=False))
# An orthogonal target-vs-other-cell (in same IPF) donor contrast versus ordinary fibroblasts waits if enough real fibroblasts exists.
print('Depth medians in fibroblasts',p[['subset','Diagnosis','TNIK_depth']].groupby(['subset','Diagnosis']).median())
print('n cells classification',meta.groupby(['Diagnosis','population']).size())
