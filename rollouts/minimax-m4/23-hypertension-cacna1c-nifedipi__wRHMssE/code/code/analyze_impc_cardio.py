#!/usr/bin/env python3
import pandas as pd,numpy as np
from scipy import stats
p='/app/analysis/results/impc_Cacna1c_cardio_nearraw.tsv'
d=pd.read_csv(p,sep='\t')
d=d[(d.procedure=='Electrocardiogram (ECG)') | (d.parameter=='Heart weight')].drop_duplicates(subset=['parameter'])
rows=[]
for _,r in d.iterrows():
 gs=[];vs=[]
 for sex in ['female','male']:
  nc=int(r[f'{sex}ControlCount']); nm=int(r[f'{sex}MutantCount']); mc=r[f'{sex}ControlMean']; mm=r[f'{sex}MutantMean']; sc=r[f'{sex}ControlSd']; sm=r[f'{sex}MutantSd']
  sp=np.sqrt(((nc-1)*sc**2+(nm-1)*sm**2)/(nc+nm-2)); J=1-3/(4*(nc+nm)-9); g=(mm-mc)/sp*J
  v=(nc+nm)/(nc*nm)+g**2/(2*(nc+nm)); gs.append(g);vs.append(v)
 g=np.average(gs,weights=1/np.array(vs)); se=np.sqrt(1/np.sum(1/np.array(vs))); z=g/se; pv=2*stats.norm.sf(abs(z))
 rows.append({'procedure':r.procedure,'parameter':r.parameter,'unit':r.unit,'female_g':gs[0],'male_g':gs[1],'meta_g':g,'se':se,'z':z,'p_unadjusted':pv,'IMPC_model_p':r.reportedP,'IMPC_significant':r.significant})
x=pd.DataFrame(rows); order=np.argsort(x.p_unadjusted); q=np.empty(len(x)); q[order]=np.minimum.accumulate((x.p_unadjusted.values[order]*len(x)/np.arange(1,len(x)+1))[::-1])[::-1]; x['q_BH_7tests']=np.minimum(q,1)
print(x.to_string(index=False))
x.to_csv('/app/analysis/results/impc_Cacna1c_cardio_reanalysis.tsv',sep='\t',index=False)
