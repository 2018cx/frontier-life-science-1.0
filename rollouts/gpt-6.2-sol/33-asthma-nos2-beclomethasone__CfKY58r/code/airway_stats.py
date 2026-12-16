"""Pre-specified contrasts on normalized GEO values; estimate effects and HC3 95% CIs."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
P=Path('/app/analysis/tables'); out=[]
def load(g):
 d=pd.read_csv(P/f'{g}_samples.tsv',sep='\t').rename(columns={'!Sample_title':'title','!Sample_source_name_ch1':'source'}); m=pd.read_csv(P/f'{g}_mapping.tsv',sep='\t'); d['set']=g
 for sym,sub in m.groupby('symbol'):
  probes=d.columns.intersection(sub.probe); 
  if len(probes):d[sym]=d[probes].median(axis=1)
 return d,m

def contrast(d,formula, coef, label):
 m=smf.ols(formula,data=d).fit(cov_type='HC3',use_t=True); c=m.conf_int().loc[coef]; out.append(dict(dataset=d['set'].iloc[0],contrast=label,formula=formula,n=int(m.nobs),estimate=m.params[coef],lo=c.iloc[0],hi=c.iloc[1],p=m.pvalues[coef]));

def two(d,a,b,genes,adj='',label=None):
 d=d[d.grp.isin([a,b])].copy();d['treat']=(d.grp==a).astype(int); l=label or f'{a} vs {b}';print(d['set'].iloc[0],l,d.grp.value_counts().to_dict());
 for y in (gene for gene in genes if gene in d):contrast(d,f'Q("{y}") ~ treat'+adj,'treat',l)

base=['NOS2','NOS1','NOS3','RPLP0','POSTN','CLCA1','SERPINB2']; ad=' + age + C(gender)'
d,_=load('GSE43696');d['grp']=d['disease state']; d['asthma']=(d.grp!='Control').astype(int);print('43696 means and metadata',d.groupby('grp')[['NOS2','age']].agg(['count','mean','std']).round(3));
for a,b in [('Moderate Asthma','Control'),('Severe Asthma','Control'),('Severe Asthma','Moderate Asthma')]:two(d,a,b,base,ad);two(d,a,b,['NOS2'],label=f'{a} vs {b} unadjusted')
contrast(d,'NOS2 ~ asthma'+ad,'asthma','All asthma vs control');

d,_=load('GSE67472'); d['grp']=d['th2 group'].fillna('healthy'); d['asthma']=(d.grp!='healthy').astype(int)
print('67472 means and metadata',d.groupby('grp')[['NOS2','age']].agg(['count','mean','std']).round(3))
for a,b in [('high','healthy'),('low','healthy'),('high','low')]:two(d,a,b,base,ad)
contrast(d,'NOS2 ~ asthma'+ad,'asthma','All asthma vs control')
marks=['POSTN','CLCA1','SERPINB2']; d['T2_index']=((d[marks]-d[marks].mean())/d[marks].std()).mean(axis=1); ds=d[d.asthma==1].copy();print('67472 asthma-only Spearman NOS2 vs 3-gene T2 index',stats.spearmanr(ds.NOS2,ds.T2_index));contrast(ds,'NOS2 ~ T2_index'+ad,'T2_index','Within asthma, per unit of T2 index');
for mark in marks:print('67472 individual T2 marker',mark,stats.spearmanr(ds.NOS2,ds[mark]));
for y in ['NOS2','NOS1','NOS3']:contrast(ds,f'{y} ~ T2_index'+ad+' + KRT5 + FOXJ1 + SCGB1A1','T2_index','Within asthma, plus three composition proxies')

d,m=load('GSE4302');d['grp']=d['sample type'];
for a,b in [('Asthmatic at baseline','Healthy control'),('Asthmatic at baseline','Smoker'),('Smoker','Healthy control')]:two(d,a,b,base)
d['id']=d.title.str.extract(r'(?i)^(\d+)SAGEA',expand=False); paired=d[d.id.notna()].copy(); before=paired[paired.grp=='Asthmatic at baseline'].set_index('id'); after=paired[paired.grp.isin(['Asthmatic after Flovent','Asthmatic after Placebo'])].set_index('id'); assert before.index.is_unique and after.index.is_unique and set(after.index)<=set(before.index)
genes=base+['FKBP5','TSC22D3']; change=after[genes].sub(before.loc[after.index,genes]);change[['set','grp']]=after[['set','grp']];print('4302 paired mean changes',change.groupby('grp')[genes].mean().round(3).to_string());two(change,'Asthmatic after Flovent','Asthmatic after Placebo',genes,label='Paired change, fluticasone minus placebo');change.to_csv(P/'GSE4302_paired_change.tsv',sep='\t')

# Co-isoform and transcript-level controls, explicitly retain every annotated fish NOS2 probe.
d,m=load('GSE41904'); d['grp']=np.where(d.title.str.contains('dmso',case=False),'vehicle','beclomethasone');fish2=list(m[m.symbol.isin(['nos2a','nos2b'])].probe)
for age,d0 in d.groupby('tissue'):two(d0,'beclomethasone','vehicle',fish2+['fkbp5','tsc22d3','rplp0'],label=age+' beclomethasone minus DMSO')

frame=pd.DataFrame(out);frame.to_csv(P/'airway_effects.tsv',sep='\t',index=False);print(frame.to_string(index=False,float_format=lambda v:f'{v:.5g}'))
