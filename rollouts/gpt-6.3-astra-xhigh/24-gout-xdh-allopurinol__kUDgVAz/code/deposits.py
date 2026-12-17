from pathlib import Path
import numpy as np,pandas as pd,statsmodels.api as sm
from scipy.stats import spearmanr,mannwhitneyu
p=next(Path('raw').glob('17463717*'));d=pd.read_excel(p);print(len(d), 'excluded flags',d.EXCLUIDOS.sum()); d=d[d.EXCLUIDOS==0].copy();print(d.groupby(d['nºlocDEPOSITO'].notna()).Uratoactualmgdl.agg(['mean','size'])); d=d[d['nºlocDEPOSITO'].notna()].reset_index(drop=True);print('unique codes',d['Códigopaciente'].nunique())
# reconstruct count of double contour + tophus findings, omitting aggregates
cols=list(d.loc[:,'RDDC':'TAIDiAG'].columns);marks=[s for s in cols if s.endswith(('DC','TF'))]; print(marks);a=d[marks];print(a.stack().value_counts());print('max missing and complete',a.isna().sum(1).max(),a.notna().all(1).sum());print('checked vs workbook',(a.gt(0).sum(1)==d['nºarticDC']+d['nºlocTOFOS']).sum());
d['anygrade']=a.gt(0).sum(1);d['highgrade']=a.ge(2).sum(1);d['anygrade_cc']=d.anygrade.where(a.notna().all(axis=1));d['dc']=a[[s for s in marks if s.endswith('DC')]].gt(0).sum(1);d['tf']=d.anygrade-d.dc
xs=['Uratoactualmgdl','Uratopromedio3añosmgdl'];ys=['anygrade','highgrade','anygrade_cc','nºlocDEPOSITO','dc','tf','Microcristales']; conf=['Edad','Sexo','IMC','FGCKDEPI'];rows=[]
for y in ys:
 for x in xs:
  v=d[[x,y]+conf].dropna(); r,p=spearmanr(v[x],v[y]);fit=sm.OLS(v[y],sm.add_constant(v[[x]+conf])).fit(cov_type='HC3');rows.append([x,y,len(v),v[y].sum(),sum(v[y]>0),r,p,fit.params[x],*fit.conf_int().loc[x]])
res=pd.DataFrame(rows,columns='exposure outcome N findings positive rho p slope lo hi'.split());print(res.round(4).to_string(index=False)); res.to_csv('tables/deposits.tsv',sep='\t',index=False)
print('aspirate',d.groupby('Tipo',dropna=False)[['Microcristales','anygrade','Uratopromedio3añosmgdl']].agg(['mean','size']).round(3));print('aspirate by anygrade',d.groupby('Microcristales').anygrade.agg(['median','mean','size']));print('MW',mannwhitneyu(*[g.anygrade for k,g in d.groupby('Microcristales')]))
print('3y sorted quarter vs findings');print(d.groupby(pd.qcut(d[xs[1]],4),observed=True)[['anygrade','highgrade']].agg(['mean','size']));print('correlation of exposures',spearmanr(d[xs[0]],d[xs[1]]));
