"""Class-level glucocorticoid perturbation evidence (not beclomethasone-specific)."""
import sys,os,re
sys.path.insert(0,'/app/analysis/scripts')
import numpy as np,pandas as pd
import statsmodels.formula.api as smf
from geo_matrix import read_series_matrix
from platform_map import read_platform
ROOT='/app/data/raw/geo';OUT='/app/analysis/results'
def rows(gpl,gene='NOS2'):
 p=read_platform(f'{ROOT}/platforms/{gpl}.txt');m=p['Gene Symbol'].fillna('').str.split(r'\s*///\s*').apply(lambda x:gene in x);return p.loc[m,'ID'].astype(str).tolist()
def choose(e,ids):
 x=e.loc[[i for i in ids if i in e.index]].apply(pd.to_numeric,errors='coerce');return x.median(axis=1).idxmax()
out=[]
# GSE161805 primary HBEC, six donors, paired treatments at 6h.
meta,s,e=read_series_matrix(f'{ROOT}/GSE161805_series_matrix.txt.gz');s=s.set_index('geo_accession');e=e[s.index]
for gene in ['NOS1','NOS2','NOS3']:
 probe=choose(e,rows('GPL15207',gene));d=s.copy();d['y']=e.loc[probe];d['donor']=d.char_subject_donor_id
 fit=smf.ols("y ~ C(char_treatment, Treatment(reference='Control (non stimulated)')) + C(donor)",data=d).fit(cov_type='HC3')
 for tr in ['Budesonide','Formoterol','Budesonide + Formoterol']:
  p='C(char_treatment, Treatment(reference=\'Control (non stimulated)\'))[T.%s]'%tr
  out.append(dict(dataset='GSE161805',cell='primary human bronchial epithelial cells',gene=gene,probe=probe,contrast=f'{tr} vs control',n_treated=int((d.char_treatment==tr).sum()),n_control=int((d.char_treatment=='Control (non stimulated)').sum()),log2_fc=float(fit.params[p]),se=float(fit.bse[p]),p_value=float(fit.pvalues[p]),model='paired donor fixed effects; HC3'))
# GSE115830 BEAS-2B, four replicates per treatment at four time points.
meta,s,e=read_series_matrix(f'{ROOT}/GSE115830_series_matrix.txt.gz');s=s.set_index('geo_accession');e=e[s.index]
for gene in ['NOS1','NOS2','NOS3']:
 probe=choose(e,rows('GPL15207',gene));d=s.copy();d['y']=e.loc[probe]
 for tp in ['1h','2h','6h','18h']:
  z=d[d.char_time_point==tp]
  fit=smf.ols("y ~ C(char_treatment, Treatment(reference='Control (non stimulated)'))",data=z).fit(cov_type='HC3')
  for tr in ['Budesonide','Formoterol','Budesonide + Formoterol']:
   p='C(char_treatment, Treatment(reference=\'Control (non stimulated)\'))[T.%s]'%tr
   out.append(dict(dataset='GSE115830',cell='BEAS-2B',gene=gene,probe=probe,contrast=f'{tr} vs control at {tp}',n_treated=int((z.char_treatment==tr).sum()),n_control=int((z.char_treatment=='Control (non stimulated)').sum()),log2_fc=float(fit.params[p]),se=float(fit.bse[p]),p_value=float(fit.pvalues[p]),model='within-timepoint OLS; HC3'))
out=pd.DataFrame(out);out.to_csv(f'{OUT}/glucocorticoid_class_perturbations.csv',index=False)
print(out[out.gene=='NOS2'].to_string(index=False))
