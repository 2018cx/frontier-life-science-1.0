import pandas as pd, numpy as np
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
D=pd.read_csv('analysis/tables/brain_donor_expression.tsv',sep='\t')
D=D[D.region.isin(['HIP','MEC','MTG','LEC','DFC'])].copy()
# These measures use the donors and regions already examined, so are sensitivity analyses.
D['braak_num']=D.braak.map({'Braak 0':0,'Braak I':1,'Braak II':2,'Braak III':3,'Braak IV':4,'Braak V':5,'Braak VI':6})
D['thal_num']=D.thal.str.split().str[-1].astype(float)
rows=[]
for group in ['Immune','Astrocyte','Sub-CA1']:
 a=D.loc[(D.group==group) & (D.ad==1)].copy()
 print(group,'donor overlap',a.groupby('region').id.nunique().to_dict(),'unique',a.id.nunique(),'repeat distribution',a.groupby('id').size().value_counts().sort_index().to_dict())
 for y in ['ISG_I','IFNG_like','NFkB_like','ISG_minus_IFNG','TYK2','IFNAR1','IFNAR2','JAK1','STAT1','STAT2','IRF9']:
  for trial,covariates in [('ADNC','C(adnc)'),('Braak_Thal','braak_num + thal_num')]:
   cols=['late','age','sex','pmi','rin','region','adnc','braak_num','thal_num','id',y]
   x=a[cols].dropna(); f=smf.ols(f'{y} ~ late + C(region) + {covariates} + age + C(sex) + pmi + rin',x)
   r=f.fit(cov_type='cluster',cov_kwds={'groups': x.id},use_t=True)
   rows.append((group, trial,y,len(x),x.id.nunique(),r.params.late,*r.conf_int().loc['late'],r.pvalues.late))
o=pd.DataFrame(rows,columns=['cell','model','outcome','n_obs','n_donors','beta','low','high','p']); o.to_csv('analysis/tables/brain_pooled.tsv',sep='\t',index=False,float_format='%.7g'); print(o.round(3).to_string(index=False))
