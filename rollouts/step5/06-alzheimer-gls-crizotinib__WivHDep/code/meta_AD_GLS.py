from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.meta_analysis import combine_effects
out=Path('analysis/results')
# recover unadjusted extreme-group effects and Welch SEs from saved normalized data
m1=pd.read_csv(out/'GSE1297_quantile_log2_probes.tsv',sep='\t',index_col=0);s1=pd.read_csv(out/'GSE1297_metadata.tsv',sep='\t',index_col=0)
g1=m1.loc[['212218_s_at','217006_x_at']].mean();a=g1[s1['stage']==3];b=g1[s1['stage']==0];e1=a.mean()-b.mean();se1=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
m2=pd.read_csv(out/'GSE29652_quantile_log2_probes.tsv',sep='\t',index_col=0);s2=pd.read_csv(out/'GSE29652_metadata.tsv',sep='\t',index_col=0)
g2=m2.loc[['212218_s_at','217006_x_at']].mean();a=g2[s2['stage']==2];b=g2[s2['stage']==0];e2=a.mean()-b.mean();se2=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))
r3=pd.read_csv(out/'GSE5281_GLS_tests.tsv',sep='\t');r3=r3[r3['probe']=='GLS_probe_mean'].iloc[0];e3=r3['log2fc'];se3=(r3['ci_high']-r3['ci_low'])/(2*1.96)
r4=pd.read_csv(out/'GSE29378_GLS_fully_adjusted.tsv',sep='\t');r4=r4[r4['term']=='ad'].iloc[0];e4=r4['estimate'];se4=(r4['ci_high']-r4['ci_low'])/(2*1.96)
study=pd.DataFrame([dict(study='GSE1297 severe vs control',effect=e1,se=se1,contrast='extreme clinical severity'),dict(study='GSE29652 Braak V-VI vs I-II astrocytes',effect=e2,se=se2,contrast='extreme Braak groups'),dict(study='GSE5281 AD vs control neurons',effect=e3,se=se3,contrast='AD adjusted region age sex'),dict(study='GSE29378 AD vs control hippocampus',effect=e4,se=se4,contrast='AD adjusted age sex region PMD')])
w=1/study['se']**2;fixed=float((w*study['effect']).sum()/w.sum());fixed_se=float(np.sqrt(1/w.sum()));fixed_p=float(2*stats.norm.sf(abs(fixed/fixed_se)))
q_stat=float(np.sum(w*(study['effect']-fixed)**2));q_df=len(study)-1;q_p=float(stats.chi2.sf(q_stat,q_df));c=float(np.sum(w)-np.sum(w**2)/np.sum(w));tau2=max(0.0,float((q_stat-q_df)/c));wr=1/(study['se']**2+tau2);random=float(np.sum(wr*study['effect'])/np.sum(wr));random_se=float(np.sqrt(1/np.sum(wr)));random_p=float(2*stats.norm.sf(abs(random/random_se)));i2=max(0.0,float((q_stat-q_df)/q_stat)) if q_stat>0 else 0.0
summary=pd.DataFrame([dict(model='fixed',effect=fixed,ci_low=fixed-1.96*fixed_se,ci_high=fixed+1.96*fixed_se,p=fixed_p,Q=q_stat,Q_df=q_df,Q_p=q_p),dict(model='random_DL_tau2_truncated_at_0',effect=random,ci_low=random-1.96*random_se,ci_high=random+1.96*random_se,p=random_p,tau2=tau2,i2=i2,Q=q_stat,Q_df=q_df,Q_p=q_p)])
study.to_csv(out/'GLS_AD_study_effects.tsv',sep='\t',index=False);summary.to_csv(out/'GLS_AD_meta.tsv',sep='\t',index=False)
print(study.to_string(index=False));print(summary.to_string(index=False))
