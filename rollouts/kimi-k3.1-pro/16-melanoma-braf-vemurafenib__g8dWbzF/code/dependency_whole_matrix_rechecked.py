from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

cols=Path('/app/data/depmap_CRISPRGeneEffect.csv').open().readline().strip().split(',')
selected=[i for i,c in enumerate(cols) if i==0 or c.startswith(('BRAF (','RAF1 (','MAP2K1 (','KRAS ('))]
e=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=selected,index_col=False).rename(columns={'Unnamed: 0':'ModelID'})
m=pd.read_csv('/app/data/depmap_Model.csv',usecols=['ModelID','PatientID','CellLineName','OncotreePrimaryDisease'])
v=set(pd.read_csv('/app/analysis/v600e_model_ids.csv').ModelID)
e=e.merge(m)
e['V600E']=e.ModelID.isin(v)
mel=e[e.OncotreePrimaryDisease.eq('Melanoma')].reset_index(drop=True)
print('melanoma complete matrix rows',len(mel),'V600E',mel.V600E.sum(),'other',(~mel.V600E).sum())
for usecols in [selected,[0,cols.index('BRAF (673)')]]:
 x=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',usecols=usecols,index_col=False).rename(columns={'Unnamed: 0':'ModelID'})
 x=x[x.ModelID.isin(mel.ModelID)].set_index('ModelID').loc[mel.ModelID]
 for gene in x.columns:
  posmask=mel.set_index('ModelID').loc[x.index].V600E
  a=x.loc[posmask,gene].dropna();b=x.loc[~posmask,gene].dropna()
  t=mannwhitneyu(a,b,alternative='less',method='exact')
  print('EXACT',gene,'n_pos',len(a),'n_neg',len(b),'median_pos',a.median(),'median_neg',b.median(),'U',t.statistic,'p',t.pvalue)
# Complete observations only; per-gene exact two-group MW is independent of missingness in other genes.
full=pd.read_csv('/app/data/depmap_CRISPRGeneEffect.csv',index_col=False).rename(columns={'Unnamed: 0':'ModelID'})
full=full[full.ModelID.isin(mel.ModelID)].set_index('ModelID').loc[mel.ModelID]
pos=mel.V600E.to_numpy();negative=~pos;n1=pos.sum();n0=negative.sum()
records=[]
completeness=(full.notna().sum(axis=0)==len(mel)).to_numpy()
print('genes',full.shape[1],'complete',completeness.sum())
X=full.to_numpy()
for j,gene in enumerate(full.columns):
 a=X[pos,j];b=X[negative,j]
 valid_a=np.isfinite(a);valid_b=np.isfinite(b);a=a[valid_a];b=b[valid_b]
 if min(len(a),len(b))<10:continue
 test=mannwhitneyu(a,b,alternative='less',method='asymptotic')
 records.append((gene,len(a),len(b),np.median(a),np.median(b),np.median(a)-np.median(b),test.statistic,test.pvalue))
res=pd.DataFrame(records,columns=['gene','n_pos','n_neg','median_pos','median_neg','delta_median','U','asymptotic_one_sided_p'])
res['BH_q']=multipletests(res.asymptotic_one_sided_p,method='fdr_bh')[1]
res['delta_median_rank']=res.delta_median.rank(method='min')
res['p_value_rank']=res.asymptotic_one_sided_p.rank(method='min')
res.to_csv('/app/analysis/dependency_whole_matrix_rechecked.csv',index=False)
print('\nSelected genes\n',res[res.gene.isin(['BRAF (673)','RAF1 (5894)','MAP2K1 (5604)','KRAS (3845)'])].to_string(index=False))
print('\nTop 10 median depletion differences among genes complete in all 66 lines\n',res[res.n_pos==45 & (res.n_neg==21)].sort_values('delta_median').head(10).to_string(index=False))
print('\nTop 10 p values among genes complete in all 66 lines\n',res[res.n_pos==45 & (res.n_neg==21)].sort_values('asymptotic_one_sided_p').head(10).to_string(index=False))
b=res[res.gene.eq('BRAF (673)')].iloc[0]
for boot in [10000]:
 rng=np.random.default_rng(673)
 d=[]
 for _ in range(boot):
  a=full.loc[pos,'BRAF (673)'].sample(frac=1,replace=True,random_state=int(rng.integers(2**32)))
  c=full.loc[negative,'BRAF (673)'].sample(frac=1,replace=True,random_state=int(rng.integers(2**32)))
  d.append(a.median()-c.median())
 print('BRAF unstratified median-difference bootstrap 95% percentile interval',np.quantile(d,[.025,.975]),'boots',boot)
