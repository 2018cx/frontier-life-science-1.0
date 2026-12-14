import pandas as pd, numpy as np, scipy.stats as st
import statsmodels.formula.api as smf
d=pd.read_csv('/app/analysis/link1/results/sample_gls_values.csv')
mm=smf.mixedlm('GLS ~ braak + age + C(sex) + pmi + ph + C(region)',data=d,groups=d['subject']).fit(reml=True,method='lbfgs')
r,p=st.spearmanr(d.GLS,d.braak)
with open('/app/analysis/link1/results/pooled_mixed_model.txt','w') as fh:
    fh.write(str(mm.summary()))
    fh.write('\nSpearman GLS~braak rho=%.4f p=%.3e n=%d\n'%(r,p,len(d)))
d2=pd.read_csv('/app/analysis/link1/results/gse48350_sample_gls.csv'); ad=d2.dropna(subset=['braak'])
r,p=st.spearmanr(ad.GLS,ad.braak)
fit=smf.ols('GLS ~ braak + age + C(sex) + C(region)',data=ad).fit()
with open('/app/analysis/link1/results/gse48350_withinAD_model.txt','w') as fh:
    fh.write('Spearman GLS~braak rho=%.4f p=%.4e n=%d\n'%(r,p,len(ad)))
    fh.write(str(fit.summary()))
print('OK', 'mixed braak p=%.4f'%mm.pvalues['braak'], 'GSE48350 spearman p=%.4f'%p)
