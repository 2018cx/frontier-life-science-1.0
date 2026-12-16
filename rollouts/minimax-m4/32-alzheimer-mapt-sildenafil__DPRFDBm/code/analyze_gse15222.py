import os,gzip
from io import StringIO
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'
meta=clean(sample_table('/app/data/raw/GSE15222_series_matrix.txt.gz'))
meta['is_AD']=meta['title'].str.startswith('WGAAD')
meta['region']=meta['source'].str.replace('neuropathologically normal frozen ','',regex=False).str.replace("Alzheimer's Disease frozen cortical tissue",'AD cortical',regex=False)
meta['age_num']=pd.to_numeric(meta['age'],errors='coerce')
meta['pmi_num']=pd.to_numeric(meta['pmi'],errors='coerce')
meta.to_csv(f'{OUT}/GSE15222_metadata.tsv',sep='\t',index=False)
print('samples',meta.shape,'AD',meta.is_AD.sum(),'control',(~meta.is_AD).sum()); print(meta.groupby(['is_AD','region']).size().to_string())
p='/app/data/raw/GSE15222_series_matrix.txt.gz'
with gzip.open(p,'rt') as f: lines=f.readlines()
i=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]; j=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
expr=pd.read_csv(StringIO(''.join(lines[i+1:j])),sep='\t',index_col=0); expr.index=expr.index.astype(str); expr.columns=[c.strip('"') for c in expr.columns]; expr=expr.apply(pd.to_numeric,errors='coerce')
print('expr',expr.shape,'missing',expr.isna().sum().sum())
with gzip.open('/app/data/raw/GPL2700.annot.gz','rt') as f: alines=f.readlines()
i=[j for j,l in enumerate(alines) if l.startswith('!platform_table_begin')][0]; j=[j for j,l in enumerate(alines) if l.startswith('!platform_table_end')][0]
ann=pd.read_csv(StringIO(''.join(alines[i+1:j])),sep='\t',dtype=str); ann=ann[ann['Gene symbol'].notna() & (ann['Gene symbol'].str.strip()!='')]; ann['ID']=ann['ID'].astype(str); ann['Gene symbol']=ann['Gene symbol'].str.strip(); ann=ann[ann.ID.isin(expr.index)]
rows=[]
for _,a in ann.iterrows():
 for s in a['Gene symbol'].split('///'):
  if s.strip(): rows.append((a.ID,s.strip()))
mapdf=pd.DataFrame(rows,columns=['ID','symbol']); vals=expr.loc[mapdf.ID].copy(); vals['symbol']=mapdf.symbol.values; gene=vals.groupby('symbol').mean(numeric_only=True)
print('gene',gene.shape,'MAPT probes',mapdf[mapdf.symbol=='MAPT'].ID.tolist())
gene=gene[meta.gsm]; gene.to_csv(f'{OUT}/GSE15222_gene_matrix.tsv.gz',sep='\t',compression='gzip')
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
present=[g for g in G if g in gene.index]
# OLS AD vs control adjusting region, age, sex where available
x=gene.loc[present].T.join(meta.set_index('gsm')[['is_AD','region','age_num','gender','pmi_num']])
x.to_csv(f'{OUT}/GSE15222_selected.tsv',sep='\t')
out=[]
for g in present:
 z=x[['is_AD','region',g]].dropna().copy()
 X=pd.get_dummies(z[['is_AD','region']],columns=['region'],drop_first=True,dtype=float); X=sm.add_constant(X.astype(float)); y=z[g].astype(float)
 fit=sm.OLS(y,X).fit(cov_type='HC3')
 out.append({'gene':g,'n':len(z),'n_AD':int(z.is_AD.sum()),'n_CTR':int((~z.is_AD).sum()),'beta_AD':fit.params['is_AD'],'se':fit.bse['is_AD'],'p':fit.pvalues['is_AD'],'mean_AD':z[z.is_AD][g].mean(),'mean_CTR':z[~z.is_AD][g].mean()})
res=pd.DataFrame(out); res['q']=multipletests(res.p,method='fdr_bh')[1]; res.to_csv(f'{OUT}/GSE15222_AD_vs_control.tsv',sep='\t',index=False)
print('\nAD vs control'); print(res.to_string(index=False))
# all genes unadjusted Welch, rank
rows=[]
for g in gene.index:
 a=gene.loc[g,meta.gsm[meta.is_AD]].dropna(); b=gene.loc[g,meta.gsm[~meta.is_AD]].dropna()
 if len(a)<3 or len(b)<3 or a.std()==0 or b.std()==0: continue
 t,p=stats.ttest_ind(a,b,equal_var=False); rows.append((g,a.mean()-b.mean(),t,p))
a=pd.DataFrame(rows,columns=['gene','diff','t','p']).sort_values('p'); a['q']=multipletests(a.p,method='fdr_bh')[1]; a.to_csv(f'{OUT}/GSE15222_allgene_AD_vs_control.tsv.gz',sep='\t',index=False,compression='gzip')
print('\nMAPT all-gene rank',a.reset_index(drop=True).index[a.reset_index(drop=True).gene=='MAPT'][0]+1,'of',len(a)); print(a[a.gene=='MAPT'].to_string(index=False))
