import os
import numpy as np,pandas as pd
from scipy import stats
from geo_extract import clean
from geo_meta import sample_table
OUT='/app/analysis/tables'
meta=clean(sample_table('/app/data/raw/GSE287651_series_matrix.txt.gz'))
meta['population']=meta['cell_type'].str.replace(' nuclei','',regex=False)
meta['group']=np.where(meta['title'].str.contains('CERAD_B'),'AD_incipient','Control')
meta['donor']=meta['title'].str.extract(r'(C\d|AD\d)')[0]
meta.to_csv(f'{OUT}/GSE287651_metadata.tsv',sep='\t',index=False)
G=['MAPT','MAP2','RBFOX3','SNAP25','SYT1','STMN2','NEFL','NEFM','SLC17A7','GAD1','PDE5A','PRKG1','GFAP','AIF1','C3','APOE','TREM2','DDIT3','ATF3','JUN','FOS','CASP3','BAX','SOD2','NQO1']
res=[]
for fn,pop in [('GSE287651_rpkm_NeuN.csv.gz','NeuN+/RBFOX1-'),('GSE287651_rpkm_NeuN_RBFOX1.csv.gz','NeuN+/RBFOX1+')]:
 d=pd.read_csv('/app/data/raw/'+fn,sep=';')
 d=d.rename(columns={'ID':'entrez','SYMBOL':'symbol'})
 # collapse duplicate symbols
 num=d.drop(columns=['entrez']).groupby(d['symbol']).sum(numeric_only=True)
 # log2 RPKM+1
 l=np.log2(num+1)
 l.to_csv(f'{OUT}/GSE287651_{pop.replace("/","_").replace("+","pos").replace("-","neg")}_log2rpkm.tsv.gz',sep='\t',compression='gzip')
 # metadata columns match names
 mm=meta[meta.population==pop].copy(); mm['col']=mm['description'].str.replace('Library name: ','',regex=False)
 # map directly by column names in file
 cols=[c for c in l.columns if c in set(mm.col)]
 x=l[cols].T.join(mm.set_index('col')[['gsm','group','donor','title']],how='left')
 x.to_csv(f'{OUT}/GSE287651_{pop.replace("/","_").replace("+","pos").replace("-","neg")}_selected.tsv',sep='\t')
 for g in [g for g in G if g in l.index]:
  a=x[x.group=='AD_incipient'][g].dropna(); b=x[x.group=='Control'][g].dropna()
  if len(a)<2 or len(b)<2: continue
  t,p=stats.ttest_ind(a,b,equal_var=False); u,pu=stats.mannwhitneyu(a,b)
  res.append({'population':pop,'gene':g,'n_AD':len(a),'n_Control':len(b),'mean_AD':a.mean(),'mean_Control':b.mean(),'diff':a.mean()-b.mean(),'welch_p':p,'mannwhitney_p':pu})
r=pd.DataFrame(res); r.to_csv(f'{OUT}/GSE287651_tests.tsv',sep='\t',index=False)
print(r.to_string(index=False))
