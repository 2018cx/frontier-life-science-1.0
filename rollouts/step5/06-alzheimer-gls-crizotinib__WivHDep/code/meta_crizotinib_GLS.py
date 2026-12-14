from pathlib import Path
import numpy as np,pandas as pd
from scipy import stats
out=Path('analysis/results')
m=pd.read_csv(out/'GSE62663_log2_ratio_probes.tsv',sep='\t',index_col=0);s=pd.read_csv(out/'GSE62663_metadata.tsv',sep='\t',index_col=0)
probes=['A_23_P39766','A_24_P294233','A_23_P308800'];g=m.loc[probes].mean();a=g[s['condition']=='crizotinib'];b=g[s['condition']=='control'];effect=a.mean()-b.mean();se=np.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b));ci=stats.ttest_ind(a,b,equal_var=False).confidence_interval();p=stats.ttest_ind(a,b,equal_var=False).pvalue
row=dict(dataset='GSE62663',contrast='crizotinib-control GLS three-probe mean',effect=effect,se=se,ci_low=ci.low,ci_high=ci.high,p=p,n_treated=len(a),n_control=len(b))
r=pd.read_csv(out/'GSE77320_crizotinib_selected_gene_effects.tsv',sep='\t');r=r[r['gene']=='GLS'].iloc[0];row2=dict(dataset='GSE77320',contrast='crizotinib-control GLS adjusted cell line',effect=r['log2fc'],se=(r['ci_high']-r['ci_low'])/(2*1.96),ci_low=r['ci_low'],ci_high=r['ci_high'],p=r['p'],n_treated=6,n_control=6)
study=pd.DataFrame([row,row2]);w=1/study['se']**2;fixed=float((w*study['effect']).sum()/w.sum());fixed_se=float(np.sqrt(1/w.sum()));q=float(np.sum(w*(study['effect']-fixed)**2));tau2=max(0.0,float(q-1)) if q>1 else 0.0;wr=1/(study['se']**2+tau2);random=float((wr*study['effect']).sum()/wr.sum());random_se=float(np.sqrt(1/wr.sum()));summary=pd.DataFrame([dict(model='fixed',effect=fixed,ci_low=fixed-1.96*fixed_se,ci_high=fixed+1.96*fixed_se,p=2*stats.norm.sf(abs(fixed/fixed_se)),Q=q,Q_p=stats.chi2.sf(q,1)),dict(model='random_DL',effect=random,ci_low=random-1.96*random_se,ci_high=random+1.96*random_se,p=2*stats.norm.sf(abs(random/random_se)),tau2=tau2,Q=q,Q_p=stats.chi2.sf(q,1))])
study.to_csv(out/'crizotinib_GLS_study_effects.tsv',sep='\t',index=False);summary.to_csv(out/'crizotinib_GLS_meta.tsv',sep='\t',index=False)
print(study.to_string(index=False));print(summary.to_string(index=False))
