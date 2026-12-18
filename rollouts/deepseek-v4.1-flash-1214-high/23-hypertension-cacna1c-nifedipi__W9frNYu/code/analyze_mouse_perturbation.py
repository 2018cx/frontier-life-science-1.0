import pandas as pd, numpy as np, json
from scipy import stats
p='/app/analysis/raw/flores_tamez/Flores-Tamez_dataset_package/dataset_Figure_6.csv'
d=pd.read_csv(p,header=None)
out={}
for panel,start in [('C',40),('D',49)]:
    groups={}
    keys=[('WT','sham'),('WT','HTN'),('S1928A','sham'),('S1928A','HTN')]
    for k,key in enumerate(keys):
        day0=d.iloc[4:9,start+2*k].astype(float).to_numpy()
        day7=d.iloc[4:9,start+2*k+1].astype(float).to_numpy()
        groups['|'.join(key)]={'day0':day0.tolist(),'day7':day7.tolist(),'delta':(day7-day0).tolist()}
    def diff_ci(a,b):
        x=np.array(groups['|'.join(a)]['delta']); y=np.array(groups['|'.join(b)]['delta'])
        est=x.mean()-y.mean(); vx=x.var(ddof=1)/len(x); vy=y.var(ddof=1)/len(y); se=np.sqrt(vx+vy)
        df=(vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1))
        crit=stats.t.ppf(.975,df)
        return {'estimate':est,'se':se,'ci95':[est-crit*se,est+crit*se], 't':est/se,'df':df,'p':2*stats.t.sf(abs(est/se),df)}
    coef={'S1928A|HTN':1,'S1928A|sham':-1,'WT|HTN':-1,'WT|sham':1}
    int_est=sum(c*np.mean(groups[k]['delta']) for k,c in coef.items())
    variances={k:np.var(groups[k]['delta'],ddof=1)/len(groups[k]['delta']) for k in coef}
    int_se=np.sqrt(sum(variances.values())); den=sum(v*v/(len(groups[k]['delta'])-1) for k,v in variances.items()); int_df=sum(variances.values())**2/den
    int_ci=stats.t.ppf(.975,int_df)*int_se; int_p=2*stats.t.sf(abs(int_est/int_se),int_df)
    out[panel]={'groups':groups,'within_HTN_WT':diff_ci(('WT','HTN'),('WT','sham')),
      'within_HTN_mutant':diff_ci(('S1928A','HTN'),('S1928A','sham')),
      'mutant_vs_WT_HTN_delta':diff_ci(('S1928A','HTN'),('WT','HTN')),
      'genotype_by_angII_interaction':{'estimate':int_est,'se':int_se,'ci95':[int_est-int_ci,int_est+int_ci],'df':int_df,'p':int_p}}
out['source']='Zenodo 16852309 CSV; n=5 paired animals/group, day7-day0; Welch contrasts'
open('/app/analysis/output/mouse_perturbation_stats.json','w').write(json.dumps(out,indent=2))
for panel in ['C','D']:
    print('\nTelemetry panel',panel)
    for g,v in out[panel]['groups'].items():
        x=np.array(v['delta']); print(g,'day0 mean',round(np.mean(v['day0']),2),'day7',round(np.mean(v['day7']),2),'delta mean',round(x.mean(),2),'sd',round(x.std(ddof=1),2))
    for k in ['within_HTN_WT','within_HTN_mutant','mutant_vs_WT_HTN_delta']:
        x=out[panel][k]; print(k,{a:(round(b,4) if isinstance(b,float) else b) for a,b in x.items()})
    x=out[panel]['genotype_by_angII_interaction']; print('genotype_by_angII_interaction',{a:(round(b,4) if isinstance(b,float) else b) for a,b in x.items()})
