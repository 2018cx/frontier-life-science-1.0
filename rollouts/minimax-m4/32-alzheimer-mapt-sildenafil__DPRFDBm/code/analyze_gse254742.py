import os
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'
meta=clean(sample_table('/app/data/raw/GSE254742_series_matrix.txt.gz'))
meta['sample']=meta.description; meta['dose']=meta.treatment.str.extract(r'(\d+) uM')[0].fillna('0').astype(float); meta['sample_index']=meta['sample'].str.extract(r'_(\d+)_S')[0].astype(int); meta['replicate']=np.where(meta['sample_index']<=6,1,2)
# map sample names exactly
cnt=pd.read_excel('/app/data/raw/GSE254742_raw_counts.xlsx'); cnt['Entrez Gene ID']=cnt['Entrez Gene ID'].astype(str); cnt=cnt.set_index('Entrez Gene ID')
# gene info map
rows=[]
with __import__('gzip').open('/app/data/raw/Homo_sapiens.gene_info.gz','rt') as f:
 for line in f:
  if line.startswith('#'): continue
  x=line.rstrip('\n').split('\t'); rows.append((x[1],x[2]))
mp=pd.DataFrame(rows,columns=['entrez','symbol']).drop_duplicates('entrez').set_index('entrez')['symbol']
cnt['symbol']=cnt.index.map(mp); cnt['symbol']=cnt['symbol'].fillna(pd.Series(cnt.index,index=cnt.index))
num=cnt.drop(columns=['symbol']).groupby(cnt['symbol']).sum()
num=num[meta['sample'].values]
lib=num.sum(axis=0); cpm=num.div(lib,axis=1)*1e6; log=np.log2(cpm+1)
log.to_csv(f'{OUT}/GSE254742_log2cpm.tsv.gz',sep='\t',compression='gzip')
meta=meta.set_index('sample'); meta=meta.loc[log.columns]
G=['MAPT','MAP2','PDE5A','PRKG1','PRKG2','GSK3B','CDK5','AKT1','CREB1','ATF4','BDNF','SYN1','SNAP25','RBFOX3','NEFL','STMN2','GFAP','AIF1','C3','APOE','TREM2','PPP2CA','PPP2R1A','MAPK1','MAPK3','PPP1CA','PPP1CB','PPP1CC','SIRT1','FOXO3']
present=[g for g in G if g in log.index]
sel=log.loc[present].T.join(meta[['gsm','dose','replicate','treatment']]); sel.to_csv(f'{OUT}/GSE254742_selected.tsv',sep='\t')
print('samples',sel.shape,'library sizes',lib.describe().to_dict())
# dose-specific paired differences vs DMSO
out=[]
for g in present:
 for dose in [10,25,50,75,100]:
  vals=[]
  for rep in [1,2]:
   d=sel[(sel.replicate==rep)&(sel.dose==dose)][g].iloc[0]; c=sel[(sel.replicate==rep)&(sel.dose==0)][g].iloc[0]; vals.append(d-c)
  out.append({'gene':g,'dose':dose,'diff_rep1':vals[0],'diff_rep2':vals[1],'mean_diff':np.mean(vals),'sd_diff':np.std(vals,ddof=1),'mean_sildenafil':sel[sel.dose==dose][g].mean(),'mean_dmso':sel[sel.dose==0][g].mean()})
r=pd.DataFrame(out); r.to_csv(f'{OUT}/GSE254742_dose_differences.tsv',sep='\t',index=False)
print('\nselected dose differences'); print(r[r.gene.isin(['MAPT','PDE5A','PRKG1','MAP2','GSK3B','CDK5','SNAP25','RBFOX3'])].to_string(index=False))
# dose slope with replicate fixed effects (descriptive; n=12)
import statsmodels.api as sm
sl=[]
for g in present:
 z=sel[['dose','replicate',g]].copy(); X=pd.get_dummies(z[['dose','replicate']],columns=['replicate'],drop_first=True,dtype=float); X=sm.add_constant(X); fit=sm.OLS(z[g].astype(float),X).fit()
 sl.append({'gene':g,'slope_log2cpm_per_uM':fit.params['dose'],'p':fit.pvalues['dose'],'r2':fit.rsquared})
s=pd.DataFrame(sl); s.to_csv(f'{OUT}/GSE254742_dose_slopes.tsv',sep='\t',index=False)
print('\nslopes'); print(s[s.gene.isin(['MAPT','PDE5A','PRKG1','MAP2','GSK3B','CDK5','SNAP25','RBFOX3'])].to_string(index=False))
# global 100uM mean log2FC and rank
D=log.copy(); diffs=[]
for g in log.index:
 vals=[]
 for rep in [1,2]:
  a=sel.index[(sel.replicate==rep)&(sel.dose==100)]; b=sel.index[(sel.replicate==rep)&(sel.dose==0)]
  # use log matrix directly by sample names
  vals.append(log.loc[g,a[0]]-log.loc[g,b[0]])
 diffs.append((g,np.mean(vals),vals[0],vals[1]))
d=pd.DataFrame(diffs,columns=['gene','mean_diff','rep1','rep2']).sort_values('mean_diff',key=lambda x: x.abs(),ascending=False); d.to_csv(f'{OUT}/GSE254742_100uM_all_gene_diffs.tsv.gz',sep='\t',index=False,compression='gzip')
print('\nMAPT 100uM',d[d.gene=='MAPT'].to_string(index=False),'rank abs',d.reset_index(drop=True).index[d.reset_index(drop=True).gene=='MAPT'][0]+1,'of',len(d))
print('top 20 100uM'); print(d.head(20).to_string(index=False))
