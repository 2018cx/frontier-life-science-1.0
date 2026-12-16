import sys,re
sys.path.insert(0,'/app/analysis/scripts')
import pandas as pd,numpy as np
import statsmodels.formula.api as smf
from geo_matrix import read_series_matrix
from platform_map import read_platform
ROOT='/app/data/raw/geo';OUT='/app/analysis/results'
meta,s,e=read_series_matrix(f'{ROOT}/GSE4302_series_matrix.txt.gz');s=s.set_index('geo_accession');e=e[s.index]
p=read_platform(f'{ROOT}/platforms/GPL570.txt')
genes=['NOS2','FKBP5','TSC22D3','DUSP1','PER1','ZBTB16','IL1B','CXCL8','CCL2']
rows=[]
for gene in genes:
 m=p['Gene Symbol'].fillna('').str.split(r'\s*///\s*').apply(lambda x:gene in x);ids=p.loc[m,'ID'].astype(str);ids=[i for i in ids if i in e.index]
 if not ids:continue
 med=e.loc[ids].apply(pd.to_numeric,errors='coerce').median(axis=1);probe=med.idxmax()
 d=s[['title','char_sample_type']].copy();d['y']=e.loc[probe];d['subject']=d.title.str.extract(r'^(\d+)SAGEA',flags=re.I)[0]
 base=d[d.char_sample_type=='Asthmatic at baseline'].set_index('subject');post=d[d.char_sample_type.isin(['Asthmatic after Flovent','Asthmatic after Placebo'])].set_index('subject')
 base=base[base.index.notna()];post=post[post.index.notna()]
 w=base[['y']].rename(columns={'y':'baseline'}).join(post[['y','char_sample_type']].rename(columns={'y':'post','char_sample_type':'treatment'}),how='inner')
 w['treated']=(w.treatment=='Asthmatic after Flovent').astype(float)
 fit=smf.ols('post ~ baseline + treated',data=w).fit(cov_type='HC3')
 rows.append(dict(gene=gene,probe=probe,n_fluticasone=int(w.treated.sum()),n_placebo=int((w.treated==0).sum()),log2_effect=float(fit.params['treated']),se=float(fit.bse['treated']),p_value=float(fit.pvalues['treated'])))
out=pd.DataFrame(rows);out.to_csv(f'{OUT}/GSE4302_fluticasone_positive_controls.csv',index=False);print(out.to_string(index=False))
