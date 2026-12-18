import sys,re,json
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm,ttest_ind
sys.path.insert(0, str(Path('/app/analysis/scripts')))
# Mapping-only half reimplemented without executing the whole count-model program.
s=open('/app/data/geo/GSE261239_samples.txt').read();metadata=[]
for b in s.split('^SAMPLE = ')[1:]:
 title=re.search(r'^!Sample_title = (.*)',b,re.M)[1];desc=re.search(r'^!Sample_description = (SS[0-9]+)',b,re.M)[1];disease=re.search(r'disease state: (.*)',b)[1];treatment=re.search(r'treatment: (.*)',b)[1];time=re.search(r'time point: (.*) min',b)[1]
 metadata.append(dict(sample=desc,person=title.split(';')[0],pair=title.split(';')[1],disease=disease,treatment=treatment,time=int(time),col=title.replace(';','_')))
m=pd.DataFrame(metadata)
frames=[]
for dis,file in [('Allergic','GSE261239_allergic_counts.tsv.gz'),('Non-allergic','GSE261239_control_counts.tsv.gz')]:
 c=pd.read_csv('/app/data/geo/'+file,sep='\t').set_index('GeneSymbol'); ix=~c.index.duplicated(keep=False)
 c=c.loc[ix]; raw=c[m.loc[m.disease==dis,'sample']]
 sf=raw.sum().values/np.exp(np.log(raw.sum()).mean());raw=raw/sf
 raw.columns=m.loc[m.disease==dis,'col'];frames.append(raw)
X=pd.concat(frames,axis=1); rows=[]
for feature in ['HRH1','HRH2','SCN9A','TRPV1','NTRK1','IL33','POSTN','CLC']:
 for t in [15,30,60,120]:
  p=m[(m.pair=='N2')&(m.time==t)]
  deltaA=X.loc[feature,p[p.disease=='Allergic'].col].values-X.loc[feature,[x.replace('N2','N1') for x in p[p.disease=='Allergic'].col]].values
  deltaC=X.loc[feature,p[p.disease!='Allergic'].col].values-X.loc[feature,[x.replace('N2','N1') for x in p[p.disease!='Allergic'].col]].values
  stat,q=ttest_ind(deltaA,deltaC,equal_var=False)
  rows.append([feature,t,len(deltaA),len(deltaC),deltaA.mean(),deltaC.mean(),stat,q])
print(pd.DataFrame(rows,columns=['feature','min','n_allergic','n_control','mean_A','mean_control','t','p_Welch']).to_string(index=False))
pd.DataFrame(rows).to_csv('/app/analysis/outputs/nasal_between_group.tsv',sep='\t',index=False)
