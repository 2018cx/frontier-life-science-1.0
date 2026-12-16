from pathlib import Path
import pandas as pd,numpy as np
from itertools import combinations
from math import comb
from scipy import stats
from statsmodels.formula.api import ols
import sys
D=Path('/app/data/raw'); T=Path('/app/analysis/tables')
genes=['PRMT5','WDR77','RB1','ESR1','MTAP','EEF2','RPA3','PCNA','RPL5','PGR','ERBB2']
def subset(file,genes):
 p=D/file
 if not p.exists() and '--preview' in sys.argv:
  p=p.with_suffix('.tmp') if p.name!='abs_cn.csv' else p.with_suffix('.csv.part')
  if not p.exists() or p.stat().st_size==0:return None
  with open(p,'rb') as f:
   take=f.seek(max(0,p.stat().st_size-(5<<20)));tail=f.read(5<<20); seek=take+tail.rindex(b'\n')+1
  import io
  with open(p,'rb') as f: p=io.BytesIO(f.read(seek))
 r=pd.read_csv(p,usecols=lambda c:c=='Unnamed: 0' or c.split(' (')[0] in genes,index_col=0);r.columns=r.columns.str.split(' (',regex=False).str[0];return r
ge=subset('gene_effect.csv',genes).add_prefix('ge_'); ex=subset('expression.csv',genes).add_prefix('ex_');dam=subset('damaging.csv',['RB1','MTAP']).add_prefix('mut_');abs_cn=subset('abs_cn.csv',['RB1','MTAP','PRMT5']);
if abs_cn is None: abs_cn=pd.DataFrame(index=ge.index,columns=['RB1','MTAP','PRMT5'],dtype=float)
ma=pd.read_csv(D/'model.csv').set_index('ModelID'); a=ma.join([ge,ex,dam,abs_cn.add_prefix('cn_')]); print('ALL SCREEN PRMT5 percentiles, n, essentials list',a.ge_PRMT5.quantile([.1,.25,.5,.75,.9]).to_dict(),a.ge_PRMT5.notna().sum(),pd.read_csv(D/'essential.csv').Essentials.str.startswith('PRMT5 ').any())
x=a[a.OncotreePrimaryDisease.eq('Invasive Breast Carcinoma') & a.EngineeredModel.isna() & a.ge_PRMT5.notna() & a.ex_ESR1.notna()].copy()
feat=x.ModelSubtypeFeatures.fillna(''); x['ER_RNA']=x.ex_ESR1>=2; x['ER_label']=feat.str.contains(r'\bER\+|\bER,',regex=True); x['ER_neg_label']=feat.str.contains(r'\bTNBC\b|\bER-',regex=True);x['RB_null']=((x.cn_RB1<=.3)|(x.mut_RB1==2)|((x.mut_RB1>=1)&(x.ex_RB1<1)));x['RB_low']=x.ex_RB1<1; x['RB_other']=((x.mut_RB1==0)&(x.ex_RB1>=1)&(x.cn_RB1.isna()|(x.cn_RB1>.3)));x['RB_extended']=x.RB_null|x.RB_low
cols=['CellLineName','PatientID','ModelSubtypeFeatures','ER_RNA','ER_label','ER_neg_label','ex_ESR1','ex_RB1','mut_RB1','cn_RB1','RB_null','RB_low','RB_other','ge_RB1','ge_PRMT5','ge_WDR77','ex_MTAP','cn_MTAP','ge_EEF2','ge_RPA3','ge_RPL5']
print('Breast panel',x.shape[0],x.PatientID.nunique(),'duplicated patients',x.loc[x.PatientID.duplicated(keep=False),['CellLineName','PatientID']].to_dict('records')); x[cols].to_csv(T/('depmap_breast_preview.csv' if '--preview' in sys.argv else 'depmap_breast.csv'))
print('candidate subgroup (all RB-null or RB-low or ER-RNA or labelled)',x.loc[x.RB_extended|x.ER_RNA|x.ER_label,cols[:3]+cols[6:17]].sort_values(['RB_null','RB_low','ex_ESR1'],ascending=False).round(3).to_string())
# Retain a single proxy-classifiable line per patient, chosen by ModelID, without looking at fitness rank.
x=x.sort_index(); x=x.loc[~(x.PatientID.notna() & x.PatientID.duplicated())]
def exact(d,outcome,case,control):
 u=d.loc[case,outcome].dropna().to_numpy(); v=d.loc[control,outcome].dropna().to_numpy(); n,m=len(u),len(v)
 if min(n,m)<1:return (n,m,None,None,None,None)
 delta=np.mean(u)-np.mean(v); w=np.r_[u,v]; total=w.sum(); stat=lambda s:s/n-(total-s)/m
 if comb(n+m,n)<=200000:
  hits=sum(abs(stat(w[list(idx)].sum()))>=abs(delta)-1e-10 for idx in combinations(range(n+m),n)); p=hits/comb(n+m,n)
 else:
  rng=np.random.default_rng(4856); hits=sum(abs(stat(rng.choice(w,size=n,replace=False).sum()))>=abs(delta)-1e-10 for _ in range(50000)); p=(hits+1)/50001
 return n,m,round(np.mean(u),4),round(np.mean(v),4),round(delta,4),round(p,5)
for name,d,cases in [('ER RNA >=2',x[x.ER_RNA], 'RB_null'),('ER documented',x[x.ER_label], 'RB_null'),('ER RNA >=2, broader RB',x[x.ER_RNA], 'RB_extended'),('ER RNA >=1',x[x.ex_ESR1>=1], 'RB_null'),('ER RNA >=3',x[x.ex_ESR1>=3], 'RB_null'),('ER RNA >=2, MTAP RNA >= 1',x[x.ER_RNA & (x.ex_MTAP>=1)], 'RB_null'),('ER negative annotated',x[x.ER_neg_label], 'RB_null'),('all invasive',x,'RB_null')]:
 print(name,'case models',d.loc[d[cases],'CellLineName'].tolist()); print(' n case,n ctrl,mean case,mean ctrl,diff,perm p',[(g,exact(d,g,d[cases],d.RB_other)) for g in ['ge_PRMT5','ge_WDR77','ge_EEF2','ge_RPA3','ge_RPL5','ge_RB1']]);
for er in ['ER_RNA','ER_label']:
 d=x[(x[er]|x.ER_neg_label)&(x.RB_null|x.RB_other)].copy();d[er]=d[er].astype(int);d['RB_null']=d.RB_null.astype(int)
 if len(d.groupby([er,'RB_null']))<4:continue
 for f in [f'ge_PRMT5 ~ {er} * RB_null',f'ge_PRMT5 ~ {er} * RB_null + ex_MTAP']:
  res=ols(f,d).fit(cov_type='HC3'); k=f'{er}:RB_null'; print(f,res.nobs,'interaction beta / CI / p',res.params[k],res.conf_int().loc[k].tolist(),res.pvalues[k]); print('group sizes',d.groupby([er,'RB_null']).size().to_dict())
