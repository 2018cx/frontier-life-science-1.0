import gzip
import pandas as pd
from scipy.stats import ttest_rel,wilcoxon
import statsmodels.api as sm
p='/app/analysis/data/geo/GSE43292_series_matrix.txt.gz'
keys={}
with gzip.open(p,'rt') as f:
 for line in f:
  if line.startswith(('!Sample_geo_accession','!Sample_source_name_ch1','!Sample_characteristics_ch1')):
   k,v=line.strip().split('\t',1)
   keys.setdefault(k,[]).append([x.strip('"') for x in v.split('\t')])
ids=keys['!Sample_geo_accession'][0]
chars=keys['!Sample_characteristics_ch1']
metadata=pd.DataFrame({'sample':ids,'source':keys['!Sample_source_name_ch1'][0],'lesion':[x.split(': ')[1]=='Atheroma plaque' for x in chars[2]],'patient':[int(x.split(': ')[1]) for x in chars[0]]})
print(metadata.groupby(['lesion','patient']).size().groupby('lesion').size())
arrays=pd.read_csv(p,sep='\t',comment='!',index_col=0,dtype=str)[ids].astype(float); arrays.index=arrays.index.astype(str)
metadata['acly']=arrays.loc['8015460'].values
pairs=metadata.pivot(index='patient',columns='lesion',values='acly')
delta=pairs[True]-pairs[False]
print('n',len(delta),'means control/plaque',pairs[False].mean(),pairs[True].mean())
print('delta',delta.mean(),'SD',delta.std(),'95%CI',sm.stats.DescrStatsW(delta).tconfint_mean())
print('paired t',ttest_rel(pairs[True],pairs[False]))
print('wilcoxon',wilcoxon(pairs[True],pairs[False]))
metadata.to_csv('/app/analysis/tables/GSE43292_ACLY_samples.csv',index=False)
print(delta.to_string())

import numpy as np
rng=np.random.default_rng(20261217)
signs=rng.choice([-1.0,1.0],size=(200000,len(delta)))
simulated=np.mean(delta.to_numpy()[None,:]*signs,axis=1)
print('paired sign-flip permutation (200000 seeded flips): observed=',float(np.mean(delta)), 'P=',(np.count_nonzero(abs(simulated)>=abs(float(np.mean(delta))))+1)/(len(simulated)+1))
