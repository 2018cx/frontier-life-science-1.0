#!/usr/bin/env python3
import gzip,io,sqlite3,os,warnings,math,re
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
warnings.filterwarnings('ignore')
mat_p='/app/data/raw/geo/GSE199231_matrix.txt.gz'
meta={}; table_lines=[]; in_table=False; header=None
with gzip.open(mat_p,'rt',errors='replace') as f:
    for line in f:
        if line.startswith('!series_matrix_table_begin'):
            in_table=True; continue
        if line.startswith('!series_matrix_table_end'):
            in_table=False; continue
        if in_table:
            if header is None: header=[x.strip('"') for x in line.rstrip('\n').split('\t')]
            else: table_lines.append(line)
        elif line.startswith('!Sample_'):
            k,vals=line.rstrip('\n').split('\t',1); meta.setdefault(k,[]).append([v.strip('"') for v in vals.split('\t')])
def one(k): return meta[k][0]
e=pd.read_csv(io.StringIO(''.join(table_lines)),sep='\t',names=header).set_index('ID_REF')
e.columns=[c.strip('"') for c in e.columns]; e.index=e.index.astype(str)
gsms=one('!Sample_geo_accession'); titles=one('!Sample_title')
smap=dict(zip(gsms,titles)); names=[smap[c] for c in e.columns]
# derive treatment and injection from titles; robust sections before first underscore
proc=[]; inj=[]
for t in names:
    mm=re.search(r'(?:^|_)(CNT|SHAM|VAGX|NaCl|CEL|SC560|INDOM)(?:-|$)',t)
    proc.append(mm.group(1) if mm else 'UNKNOWN')
    inj.append('LPS' if t.endswith('-I') else ('Saline' if t.endswith('-III') else 'none'))
sample=pd.DataFrame({'gsm':e.columns,'title':names,'pretreatment':proc,'injection':inj})
# platform annotation from Bioconductor SQLite plus NCBI Rat gene_info
db='/app/analysis/annotation/ragene21sttranscriptcluster.db/inst/extdata/ragene21sttranscriptcluster.sqlite'
con=sqlite3.connect(db)
pmap=pd.read_sql_query('select probe_id,gene_id from probes',con).dropna()
gi=pd.read_csv('/app/data/raw/Rattus_norvegicus.gene_info.gz',sep='\t',dtype=str)
gi=gi[['GeneID','Symbol']]
pmap['GeneID']=pmap.gene_id.astype(str); gi['GeneID']=gi.GeneID.astype(str)
pmap=pmap.merge(gi,on='GeneID',how='left').drop(columns=['gene_id'])
pmap=pmap[pmap.probe_id.isin(e.index)].drop_duplicates('probe_id').set_index('probe_id')
e=np.log2(e.loc[pmap.index])
genes=pmap.Symbol.fillna('').values
# OLS helper: design matrix rows are samples
def ols_contrast(X,Y,contrast,df):
    beta=np.linalg.pinv(X)@Y
    resid=Y-X@beta; mse=(resid**2).sum(0)/df
    cov=np.linalg.pinv(X.T@X)
    v=np.asarray(contrast,float)@cov@np.asarray(contrast,float)
    se=np.sqrt(np.maximum(v*mse,0)); est=beta.T@np.asarray(contrast,float)
    t=np.divide(est,se,out=np.zeros_like(est),where=se>0)
    p=np.where(se>0,2*stats.t.sf(np.abs(t),df),1.)
    return est,t,p
res=pd.DataFrame({'probe':e.index,'GeneID':pmap.GeneID.values,'symbol':genes})
# Drug-arm analysis excluding CNT and surgery arms: NaCl/CEL/SC560/INDOM only
fac=['NaCl','CEL','SC560','INDOM']
m=sample.pretreatment.isin(fac) & sample.injection.isin(['LPS','Saline'])
s=sample[m].copy(); Y=e.loc[:,s.gsm].to_numpy(float).T
# Full 2x4 factorial model: intercept + LPS + 3 drug indicators + 3 interactions
X=[]
for _,r in s.iterrows():
    lps=1. if r.injection=='LPS' else 0.
    d=[1. if r.pretreatment==x else 0. for x in fac[1:]]
    X.append([1.,lps]+d+[lps*z for z in d])
X=np.array(X); df=len(s)-X.shape[1]
# Pairwise interaction contrasts relative to NaCl
for j,dr in enumerate(fac[1:]):
    c=[0.]*len(X[0]); c[5+j]=1. # relevant interaction column: intercept/lps then 3 drugs => indices 5,6,7
    est,t,p=ols_contrast(X,Y,c,df)
    res[f'{dr}_interaction_log2']=est;res[f'{dr}_interaction_t']=t;res[f'{dr}_interaction_p']=p;res[f'BH_{dr}_interaction']=multipletests(p,method='fdr_bh')[1]
# Full LPS x drug interaction F test: compare main-effects model to interaction model
X0=[]
for _,r in s.iterrows():
    lps=1. if r.injection=='LPS' else 0.; d=[1. if r.pretreatment==x else 0. for x in fac[1:]]
    X0.append([1.,lps]+d)
X0=np.array(X0)
b0=np.linalg.pinv(X0)@Y; b1=np.linalg.pinv(X)@Y
sse0=((Y-X0@b0)**2).sum(0); sse1=((Y-X@b1)**2).sum(0); df0=len(s)-X0.shape[1]; df1=len(s)-X.shape[1]
num=(sse0-sse1)/(df0-df1); den=sse1/df1; F=np.divide(num,den,out=np.zeros_like(num),where=den>0)
pF=stats.f.sf(F,df0-df1,df1); pF=np.where(den>0,pF,1.)
res['lps_x_drug_F']=F;res['lps_x_drug_p']=pF;res['BH_lps_x_drug']=multipletests(pF,method='fdr_bh')[1]
# LPS vs saline within each pretreatment (Welch t-test, vectorized)
for dr in fac:
    sel=sample.pretreatment.eq(dr)&sample.injection.isin(['LPS','Saline'])
    ss=sample[sel]; A=e.loc[:,ss[ss.injection=='Saline'].gsm].to_numpy(float).T; L=e.loc[:,ss[ss.injection=='LPS'].gsm].to_numpy(float).T
    tt,pp=stats.ttest_ind(L,A,axis=0,equal_var=False)
    est=L.mean(0)-A.mean(0)
    res[f'{dr}_LPS_log2FC']=est;res[f'{dr}_LPS_p']=pp;res[f'BH_{dr}_LPS']=multipletests(np.nan_to_num(pp,nan=1),method='fdr_bh')[1]
    res[f'{dr}_saline_mean']=A.mean(0);res[f'{dr}_LPS_mean']=L.mean(0)
os.makedirs('/app/analysis/tables',exist_ok=True)
res.to_csv('/app/analysis/tables/GSE199231_hypothalamus_results.csv',index=False)
sample.to_csv('/app/analysis/tables/GSE199231_samples.csv',index=False)
# Aggregate duplicate probes by taking probe with strongest absolute |LPS effect| per symbol for display; retain full table for all
pd.set_option('display.max_columns',50)
print('sample table')
print(sample.groupby(['pretreatment','injection']).size().to_string())
print('mapped probes',len(res),'mapped symbols',res.symbol.replace('',np.nan).nunique())
print('BH<.05 NaCl LPS',int((res.BH_NaCl_LPS<.05).sum()),'BH<.05 any drug interaction',int((res.BH_lps_x_drug<.05).sum()))
# Select strongest probe/symbol by max average expression for target list (usually unambiguous)
targets=['Ptgs1','Ptgs2','Ptges','Ptges2','Ptges3','Ptgis','Hpgd','Akr1a1','Akr1b1','Ptgdr','Ptgdr2','Ptger1','Ptger2','Ptger3','Ptger4','Ptgfr','Ptgir','Tbxa2r','Slco2a1','Fos','Egr1','Junb','Nr4a1','Il1b','Il6','Tnf','Ccl2','Cxcl1','Socs3','Cebpb','Nfkbia','Nfkbiz','Bdnf']
cols=['symbol','probe','NaCl_saline_mean','NaCl_LPS_mean','NaCl_LPS_log2FC','NaCl_LPS_p','BH_NaCl_LPS','CEL_interaction_log2','CEL_interaction_p','BH_CEL_interaction','SC560_interaction_log2','SC560_interaction_p','BH_SC560_interaction','INDOM_interaction_log2','INDOM_interaction_p','BH_INDOM_interaction','lps_x_drug_F','lps_x_drug_p','BH_lps_x_drug']
t=res[res.symbol.isin(targets)].copy()
t['exprrank']=t[['NaCl_saline_mean','NaCl_LPS_mean']].mean(axis=1)
t=t.sort_values('exprrank',ascending=False).drop_duplicates('symbol').sort_values('symbol')
print('\nTARGET GENES order: LPS FC, p, BH; inhibitor interaction log2')
print(t[cols].to_string(index=False))
# Summarize interaction directions/counts among strongly LPS-induced genes in NaCl
ind=res[(res.BH_NaCl_LPS<.05)&(res.NaCl_LPS_log2FC>0.5)].drop_duplicates('symbol')
print('\nNaCl LPS-induced BH<.05 & FC>0.5 n=',len(ind))
for dr in fac[1:]:
    x=ind[f'{dr}_interaction_log2'].dropna()
    print(dr,'median interaction',float(np.median(x)) if len(x) else None,'mean',float(x.mean()) if len(x) else None,'negative fraction',float((x<0).mean()) if len(x) else None,'BH interaction among induced',int((ind[f'BH_{dr}_interaction']<.05).sum()))
