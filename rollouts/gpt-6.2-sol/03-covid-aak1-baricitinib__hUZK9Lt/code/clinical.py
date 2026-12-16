from pathlib import Path
import csv, gzip
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import gmean
p=Path(__file__).parent
raw=p/'raw'
with gzip.open(raw/'GSE152075_series_matrix.txt.gz','rt') as f:
    fields={}
    for line in csv.reader(f, delimiter='\t'):
        if not line: continue
        if line[0]=='!Sample_title': fields['sample']=line[1:]
        if line[0]=='!Sample_characteristics_ch1':
            vals=[s.split(': ',1) for s in line[1:]]
            assert len({x[0] for x in vals})==1
            fields[vals[0][0]]=[x[-1] for x in vals]
m=pd.DataFrame(fields).set_index('sample').rename(columns={'sars-cov-2 positivity':'status','sequencing_batch':'batch','n1_ct':'ct'})
x=pd.read_csv(raw/'GSE152075_raw_counts_GEO.txt.gz',sep=r'\s+',index_col=0)
assert x.index.is_unique and set(x.columns)==set(m.index)
m=m.loc[x.columns].copy(); m['positive']=m.status.map({'pos':1,'neg':0}); assert m.positive.notna().all()
for k in ['age','ct']: m[k]=pd.to_numeric(m[k],errors='coerce')
m.loc[~m.gender.isin(['M','F']),'gender']=None
m['depth']=x.sum(); print('counts shape',x.shape,'depth',m.depth.min(),m.depth.median(),m.depth.max()); print(pd.crosstab(m.batch,m.status)); print(m.groupby('status')[['age','gender','ct']].count())
use=(x>0).mean(axis=1)>=.5; present=x.loc[use].where(x.loc[use]>0); print('genes for positive-count median ratio',use.sum()); ref=np.exp(np.log(present).mean(axis=1)); sf=present.div(ref,axis=0).median(); sf=sf/gmean(sf)
overlap=m.groupby('batch').positive.transform('nunique')==2; print('shared batches',m.loc[overlap,'status'].value_counts().to_dict()); complete=m.dropna(subset=['age','gender']); print('complete-case batch overlap',pd.crosstab(complete.batch,complete.status).loc[lambda z:(z>0).all(axis=1)]); shared=complete.groupby('batch').positive.transform('nunique')==2
for gene in ['AAK1','ISG15','MX1','PPIA']:
    m[gene]=np.log2(x.loc[gene]/sf+0.5); m[gene+'_cpm']=np.log2(x.loc[gene]/(m.depth/1e6)+0.5)
    print(gene,'detected',int((x.loc[gene]>0).sum()),'median raw',x.loc[gene].median())
rows=[]
def fit(gene,model,rhs,term,data):
    f=smf.ols(f'{gene} ~ {rhs}',data=data).fit(cov_type='HC3',use_t=True)
    assert np.linalg.matrix_rank(f.model.exog)==f.model.exog.shape[1]
    lo,hi=f.conf_int().loc[term]; rows.append((gene,model,int(f.nobs),f.params[term],lo,hi,f.pvalues[term]))
for g in ['AAK1','ISG15','MX1','PPIA']:
    fit(g,'Unadjusted','positive','positive',m)
    fit(g,'Batch adjusted, shared batches only','positive+C(batch)','positive',m[overlap])
    fit(g+'_cpm','CPM sensitivity','positive+C(batch)','positive',m[overlap])
    fit(g,'Positive only; association per Ct cycle','ct+C(batch)+age+C(gender)','ct',m[(m.positive==1)&m.ct.notna()&m.age.notna()&m.gender.notna()])
r=pd.DataFrame(rows,columns=['gene','model','n','log2_effect','ci95_lo','ci95_hi','p']); print(r.to_string(index=False,float_format=lambda x:f'{x:.5g}')); r.to_csv(p/'tables'/'clinical.tsv',sep='\t',index=False)
