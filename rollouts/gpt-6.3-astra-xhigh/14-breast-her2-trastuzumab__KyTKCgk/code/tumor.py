from pathlib import Path
import os, gzip, numpy as np, pandas as pd, scipy.stats as st, statsmodels.formula.api as smf
from statsmodels.stats.proportion import proportion_confint
os.chdir(Path(__file__).resolve().parent)
def xena(f,genes):
 with gzip.open(next(Path('raw').glob(f+'*.gz')),'rt') as h:
  ids=next(h).strip().split('\t')[1:]; data={}
  for line in h:
   g,tail=line.rstrip('\n').split('\t',1)
   if g in genes:
    assert g not in data
    data[g]=pd.to_numeric(np.array(tail.split('\t')),errors='coerce')
  assert set(data)==set(genes),set(genes)-set(data)
  a=pd.DataFrame(data,index=ids);assert a.index.is_unique
  return a
def prim(a):
 a=a[a.index.str.endswith('-01')].copy();a.index=a.index.str[:12];assert a.index.is_unique;return a
c=prim(xena('Gistic*all_thresholded',['ERBB2','GRB7','STARD3','TOP2A'])).add_prefix('call_')
v=prim(xena('Gistic*all_data',['ERBB2'])).rename(columns={'ERBB2':'dose'})
r=xena('HiSeq',['ERBB2','GRB7','STARD3','MKI67','ESR1','EGFR','RPLP0','ERBB3','EPCAM'])
p=prim(xena('RPPA',['HER2-M-V','HER2_pY1248-R-C','HER2_pY1248-R-V','HER3_pY1289-R-C','EGFR-R-V','Akt_pS473-R-V','MAPK_pT202_Y204-R-V','S6_pS235_S236-R-V']))
print('primary calls',c.call_ERBB2.value_counts().to_dict(), 'primary RNA',len(prim(r)), 'primary RPPA',len(p))
normal=r[r.index.str.endswith('-11')].ERBB2.copy();normal.index=normal.index.str[:12]; print('normal N,median,95pct',len(normal),normal.median(),normal.quantile(.95))
a=c.join(v).join(prim(r)).join(p).join(normal.rename('normal')); a['amp']=a.call_ERBB2==2
print('amplified frequency',a.amp.mean(),proportion_confint(a.amp.sum(),len(a),method='wilson'))
print('co-amplification',a[a.amp].filter(regex='call_').eq(2).sum().to_dict());print('copy stratified medians')
print(a.groupby('call_ERBB2')[['dose','ERBB2','HER2-M-V','HER2_pY1248-R-C']].agg(['count','median']).to_string())
a.to_csv('out/tcga.tsv',sep='\t'); rng=np.random.default_rng(989)
print('endpoint, n+, n-, med+, med-, delta, bootstrap 95%, U-AUC, two-sided MW p')
for name in ['ERBB2','HER2-M-V','HER2_pY1248-R-C','HER2_pY1248-R-V','HER3_pY1289-R-C','Akt_pS473-R-V','MAPK_pT202_Y204-R-V','S6_pS235_S236-R-V','EGFR-R-V','GRB7','STARD3','EGFR','MKI67','RPLP0']:
 x,y=[a.loc[a.amp==z,name].dropna().values for z in [True,False]]
 if not len(x)*len(y):continue
 u,pv=st.mannwhitneyu(x,y);boot=lambda s:np.median(rng.choice(s,(3000,len(s))),axis=1)
 print(name,len(x),len(y),*np.round([np.median(x),np.median(y),np.median(x)-np.median(y),*np.quantile(boot(x)-boot(y),[.025,.975]),u/len(x)/len(y)],4),'%.3g'%pv)
cl=prim(pd.read_table('raw/clinical.txt',index_col=0,low_memory=False))[['her2_immunohistochemistry_level_result','lab_procedure_her2_neu_in_situ_hybrid_outcome_type']]; cl.columns=['IHC','ISH'];a=a.join(cl)
for k in ['IHC','ISH']:print(pd.crosstab(a.amp,a[k]))
for k,g in a.groupby('amp'):
 d=(g.ERBB2-g.normal).dropna();print(k,'paired change',len(d),d.median(),(d>0).sum(),st.wilcoxon(d).pvalue)
x=a.dropna(subset=['ERBB2']);print(pd.crosstab(x.amp,x.ERBB2>normal.quantile(.95)))
for name in ['HER2_pY1248-R-C','HER2_pY1248-R-V']:
 z=smf.ols('Q("'+name+'") ~ amp + Q("HER2-M-V")',a).fit(cov_type='HC3');print(name,'phospho adj total',z.params.to_dict(),z.conf_int().loc['amp[T.True]'].values,z.pvalues.to_dict())
for pair in [['dose','ERBB2'],['ERBB2','HER2-M-V'],['ERBB2','HER2_pY1248-R-V']]:
 y=a[pair].dropna();print(pair,len(y),st.spearmanr(*y.values.T))
print('high by both RNA>normal95 and CN; IHC'); print(pd.crosstab(x.amp & (x.ERBB2>normal.quantile(.95)),x.IHC))
a.to_csv('out/tcga.tsv',sep='\t')
