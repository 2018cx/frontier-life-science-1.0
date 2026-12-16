import os,gzip,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'; os.makedirs(OUT,exist_ok=True)
meta=clean(sample_table('/app/data/raw/GSE122063_series_matrix.txt.gz'))
meta['diagnosis']=meta['patient_diagnosis']
meta['subject']=meta['subject_id'].astype(str); meta['region']=meta['brain_region']
meta['subject_region']=meta['subject']+'__'+meta['region']
meta.to_csv(f'{OUT}/GSE122063_metadata.tsv',sep='\t',index=False)
print('samples',meta.shape,'subjects',meta.subject.nunique(),'subject_regions',meta.subject_region.nunique())
print(meta.groupby(['diagnosis','region']).subject.nunique().to_string())
# expression table
p='/app/data/raw/GSE122063_series_matrix.txt.gz'
with gzip.open(p,'rt') as f:
 lines=f.readlines()
i=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_begin')][0]
j=[j for j,l in enumerate(lines) if l.startswith('!series_matrix_table_end')][0]
from io import StringIO
expr=pd.read_csv(StringIO(''.join(lines[i+1:j])),sep='\t',index_col=0)
expr.index=expr.index.astype(str); expr.columns=[c.strip('"') for c in expr.columns]
expr=expr.apply(pd.to_numeric,errors='coerce')
print('expr',expr.shape,'missing',expr.isna().sum().sum())
# platform annotation
ann=pd.read_csv('/app/data/raw/GPL16699_platform_table.txt',sep='\t',dtype=str)
ann=ann[ann['GENE_SYMBOL'].notna() & (ann['GENE_SYMBOL'].str.strip()!='')]
ann['ID']=ann['ID'].astype(str); ann['GENE_SYMBOL']=ann['GENE_SYMBOL'].str.strip()
# some symbols have multiple entries; split semicolon? inspect
print('annotation rows',ann.shape,'unique probes',ann.ID.nunique(),'unique symbols',ann.GENE_SYMBOL.nunique())
# map probes to symbols, collapse probes per symbol by mean
ann=ann[ann.ID.isin(expr.index)]
mapped=expr.loc[ann.ID].copy(); mapped['symbol']=ann.set_index('ID').loc[mapped.index,'GENE_SYMBOL'].values
gene=mapped.groupby('symbol').mean(numeric_only=True)
print('gene matrix',gene.shape)
# collapse technical replicates to subject-region means
sample_to_sr=meta.set_index('gsm')['subject_region']
gene_sr=gene.T.groupby(sample_to_sr).mean().T
# metadata subject-region
srm=meta.groupby('subject_region').agg(subject=('subject','first'),region=('region','first'),diagnosis=('diagnosis','first'),age=('age','first'),sex=('sex','first'),pmi=('pmi','first')).reset_index().set_index('subject_region')
srm=srm.loc[gene_sr.columns]
srm.to_csv(f'{OUT}/GSE122063_subject_region_metadata.tsv',sep='\t')
# log2 values already; save
gene_sr.to_csv(f'{OUT}/GSE122063_gene_subject_region.tsv.gz',sep='\t',compression='gzip')
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
present=[g for g in G if g in gene_sr.index]
sel=gene_sr.loc[present].T.join(srm)
sel.to_csv(f'{OUT}/GSE122063_selected.tsv',sep='\t')
# group tests by region and combined donor-level average across regions
out=[]
for mode in ['subject_region','subject_mean']:
 if mode=='subject_region':
  dat=sel.copy(); dat['unit']=dat.index
 else:
  dat=sel.groupby('subject')[present].mean().join(srm.groupby('subject').agg(diagnosis=('diagnosis','first'),region=('region','first')))
  dat['unit']=dat.index
 for region in ['frontal cortex','temporal cortex','all']:
  x=dat if region=='all' else dat[dat.region==region]
  for g in present:
   vals=[x[x.diagnosis==k][g].dropna().values for k in ['Control',"Alzheimer's disease",'Vascular dementia']]
   if any(len(v)<2 for v in vals): continue
   f,pv=stats.f_oneway(*vals); kw,pk=stats.kruskal(*vals)
   out.append({'mode':mode,'region':region,'gene':g,'n':','.join(str(len(v)) for v in vals),'means':','.join(f'{v.mean():.4f}' for v in vals),'anova_p':pv,'kruskal_p':pk})
res=pd.DataFrame(out); res.to_csv(f'{OUT}/GSE122063_group_tests.tsv',sep='\t',index=False)
print('\nselected tests'); print(res[res.gene.isin(['MAPT','RBFOX3','SNAP25','NEFL','GFAP','PDE5A','C3'])].to_string(index=False))
# pairwise AD vs control, VaD vs control, AD vs VaD in subject means all regions
x=sel.groupby('subject')[present].mean().join(srm.groupby('subject').agg(diagnosis=('diagnosis','first'),region=('region','first')))
print('\nPairwise subject-mean all regions')
for g in ['MAPT','RBFOX3','SNAP25','NEFL','GFAP','PDE5A','C3','APOE']:
 for a,b in [('Control',"Alzheimer's disease"),('Control','Vascular dementia'),("Alzheimer's disease",'Vascular dementia')]:
  A=x[x.diagnosis==a][g];B=x[x.diagnosis==b][g]
  print(g,a,b,'n',len(A),len(B),'diff',A.mean()-B.mean(),'welch',stats.ttest_ind(A,B,equal_var=False).pvalue,'mw',stats.mannwhitneyu(A,B).pvalue)
# all-gene AD vs control and VaD vs control, subject mean, report MAPT rank
allx=gene_sr.T.groupby(srm.subject).mean().T
allmeta=srm.groupby('subject').agg(diagnosis=('diagnosis','first'))
for a,b in [('Control',"Alzheimer's disease"),('Control','Vascular dementia'),("Alzheimer's disease",'Vascular dementia')]:
 rows=[]
 for g in allx.index:
  A=allx.loc[g,allmeta.index[allmeta.diagnosis==a]].dropna(); B=allx.loc[g,allmeta.index[allmeta.diagnosis==b]].dropna()
  if len(A)<3 or len(B)<3 or A.std()==0 or B.std()==0: continue
  t,p=stats.ttest_ind(A,B,equal_var=False); rows.append((g,A.mean()-B.mean(),t,p))
 d=pd.DataFrame(rows,columns=['gene','diff','t','p']).sort_values('p'); d['q']=multipletests(d.p,method='fdr_bh')[1]
 d.to_csv(f'{OUT}/GSE122063_{a.replace(" ","_").replace("/","_")}_vs_{b.replace(" ","_").replace("/","_")}_allgenes.tsv.gz',sep='\t',index=False,compression='gzip')
 print('\n',a,'vs',b,'MAPT',d[d.gene=='MAPT'].to_string(index=False),'rank',d.reset_index(drop=True).index[d.reset_index(drop=True).gene=='MAPT'][0]+1,'of',len(d))
