import sys
sys.path.insert(0,'/app/analysis/scripts')
import numpy as np,pandas as pd
from scipy import stats
from geo_matrix import read_series_matrix
from platform_map import read_platform
ROOT='/app/data/raw/geo';OUT='/app/analysis/results'

def dl_meta(effects,ses,labels):
    y=np.asarray(effects,float);v=np.asarray(ses,float)**2;w=1/v
    fixed=(w*y).sum()/w.sum();Q=(w*(y-fixed)**2).sum();df=len(y)-1
    c=w.sum()-(w**2).sum()/w.sum();tau2=max(0,(Q-df)/c) if c>0 else 0
    wr=1/(v+tau2);random=(wr*y).sum()/wr.sum();se=np.sqrt(1/wr.sum())
    I2=max(0,(Q-df)/Q)*100 if Q>0 else 0
    return dict(k=len(y),fixed=fixed,fixed_se=se if False else np.sqrt(1/w.sum()),fixed_p=2*stats.norm.sf(abs(fixed/np.sqrt(1/w.sum()))),
                random=random,random_se=se,random_ci_low=random-1.96*se,random_ci_high=random+1.96*se,random_p=2*stats.norm.sf(abs(random/se)),
                Q=Q,Q_p=stats.chi2.sf(Q,df) if df>0 else np.nan,I2=I2,tau2=tau2,labels=';'.join(labels))

# Any-asthma estimate in GSE63142, then combine with two independent airway-epithelium cohorts.
meta,s,e=read_series_matrix(f'{ROOT}/GSE63142_series_matrix.txt.gz');s=s.set_index('geo_accession');e=e[s.index]
y=e.loc['A_23_P502464'].astype(float);g=s.char_individual.map(lambda x:'asthma' if x!='control' else 'control')
import statsmodels.formula.api as smf
d=pd.DataFrame({'y':y,'asthma':(g=='asthma').astype(float)},index=s.index)
fit=smf.ols('y ~ asthma',data=d).fit(cov_type='HC3')
r=pd.read_csv(f'{OUT}/disease_association_results.csv')
a=r[(r.dataset=='GSE67472')&(r.gene=='NOS2')&(r.contrast=='asthma vs healthy')].iloc[0]
b=r[(r.dataset=='GSE4302')&(r.gene=='NOS2')&(r.contrast=='Asthmatic at baseline vs Healthy control')].iloc[0]
air=dl_meta([a.log2_fc,b.log2_fc,fit.params['asthma']],[a.se,b.se,fit.bse['asthma']],['GSE67472','GSE4302','GSE63142'])
air.update(scope='any asthma vs control; airway epithelium',gene='NOS2')
print('GSE63142 any asthma',fit.params['asthma'],fit.bse['asthma'],fit.pvalues['asthma'],int(d.asthma.sum()),int((d.asthma==0).sum()))
print('airway meta',air)

# Severity: severe vs mild/moderate in three cohorts from distinct settings.
# GSE67940/GSE130499 are retained as sensitivity because their asthma-program provenance may overlap GSE63142.
sev=[]
for ds,contrast in [('GSE63142','severe asthmatic vs not severe asthmatic'),('GSE76262','severe asthma vs moderate asthma')]:
    x=r[(r.dataset==ds)&(r.gene=='NOS2')&(r.contrast==contrast)]
    # use primary model (first row for GSE76262, age+sex only)
    x=x.iloc[0];sev.append((x.log2_fc,x.se,ds))
d=pd.read_csv(f'{OUT}/GSE136587_deseq2_nos.csv');x=d[(d.gene=='NOS2')&(d.contrast=='severe vs mild')].iloc[0];sev.append((x.log2_fc,x.se,'GSE136587'))
sevmeta=dl_meta([z[0] for z in sev],[z[1] for z in sev],[z[2] for z in sev]);sevmeta.update(scope='severe vs mild/moderate; mixed airway compartments',gene='NOS2')
print('severity meta',sevmeta)
pd.DataFrame([air,sevmeta]).to_csv(f'{OUT}/nos2_meta_analysis.csv',index=False)
