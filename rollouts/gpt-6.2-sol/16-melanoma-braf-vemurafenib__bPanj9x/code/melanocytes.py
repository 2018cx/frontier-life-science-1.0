from pathlib import Path
import itertools,json, re
import pandas as pd,numpy as np
r=Path('/app/data/raw');o=Path('/app/analysis/tables');x=pd.read_csv(r/'melanocyte_counts.gz',index_col=0);print('matrix',x.shape,'column sums',x.sum().to_dict());
# Median ratio size factors, then log2 transform. Use all genes with a nonzero count in every sample for the reference.
positive=x[(x>0).all(axis=1)]; gm=np.exp(np.log(positive).mean(axis=1)); sf=positive.div(gm,axis=0).median();print('normalization features and sample size factors',len(positive),sf.round(3).to_dict()); y=np.log2(x.div(sf)+1);
keys=json.loads((r/'marker_ensembl.json').read_text());genes={v:k for k,v in keys.items() if v in y.index};y=y.rename(index=genes);m=['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5'];h=['ACTB','GAPDH','PPIA','RPLP0','TBP','HPRT1'];s=['BRAF','CDKN2A','CDKN1A','MKI67','CCND1'];print('detected genes',list(genes.values()));
score=[]
for medium in ['CTL','Dsg1']:
 for test,ctl in [('M','WT'),('M','C'),('WT','C')]:
  # Keep the sample suffix together across conditions, using the deposited design labels.
  d=pd.DataFrame({k:y[f'{test}_{medium}_{k}']-y[f'{ctl}_{medium}_{k}'] for k in ['3','4','6']});sub=d.reindex(m+h+s); print(medium,test,ctl,sub.round(3).to_string());print('MAPK summary by suffix',d.reindex(m).median().round(3).to_dict(),'control',d.reindex(h).median().round(3).to_dict());sub.to_csv(o/f'GSE255546_{medium}_{test}_vs_{ctl}.csv')
  if test=='M' and ctl=='WT': score.extend(d.reindex(m).median().tolist())
pair=np.array(score).reshape(2,3).mean(axis=0);null=np.array([np.mean(pair*np.array(z)) for z in itertools.product([-1,1],repeat=3)]); print('average across media for each suffix',pair,'mean',pair.mean(),'exploratory one-sided block sign flip',np.mean(null>=pair.mean()-1e-12));
