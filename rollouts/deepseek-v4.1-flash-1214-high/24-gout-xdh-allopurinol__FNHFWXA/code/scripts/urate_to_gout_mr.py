import pandas as pd, numpy as np
from scipy.stats import chi2,norm,t
D=pd.read_csv('/app/analysis/out/urate_gout_regional_instruments.tsv',sep='\t')
# orient exposure positive; outcome direction follows
for i,r in D.iterrows():
    s=1 if r.urate_beta>0 else -1
    D.loc[i,'bx']=s*r.urate_beta;D.loc[i,'by']=s*r.gout_beta

def wmedian(ratio,weights):
    o=np.argsort(ratio);r=np.asarray(ratio)[o];w=np.asarray(weights)[o];c=np.cumsum(w)/np.sum(w)
    return float(r[np.searchsorted(c,.5)])
# IVW fixed/random and Cochran
w=1/(D.gout_se**2/(D.bx**2)) # exact = bx^2/se_out^2
b=float(np.sum(w*(D.by/D.bx))/np.sum(w));se=float(np.sqrt(1/np.sum(w)))
Q=float(np.sum(w*(D.by/D.bx-b)**2));df=len(D)-1;tau2=max(0,(Q-df)/(np.sum(w)-np.sum(w*w)/np.sum(w)))
se_re=float(np.sqrt(1/np.sum(w)+tau2));p_re=2*norm.sf(abs(b/se_re))
# weighted median and bootstrap
rat=np.asarray(D.by/D.bx);wmw=np.asarray(D.bx**2/D.gout_se**2)
bm=wmedian(rat,wmw)
rng=np.random.default_rng(20261217); boots=[]
for _ in range(20000):
    ix=rng.integers(0,len(D),len(D)); boots.append(wmedian(rat[ix],wmw[ix]))
sem=np.std(boots,ddof=1);pm=2*norm.sf(abs(bm/sem))
# MR Egger via WLS regression with HC1 covariance
import statsmodels.api as sm
X=sm.add_constant(np.asarray(D.bx)); model=sm.WLS(np.asarray(D.by),X,weights=1/np.asarray(D.gout_se)**2).fit(cov_type='HC1')
print('Instruments',len(D))
print(D[['region','rsid','bx','by','urate_se','gout_se','gout_p']].to_string(index=False))
print(f'IVW fixed beta={b:.6g} se={se:.6g} p={2*norm.sf(abs(b/se)):.4g}')
print(f'IVW random beta={b:.6g} se={se_re:.6g} p={p_re:.4g} Q={Q:.3f} df={df} phet={chi2.sf(Q,df):.4g} I2={max(0,(Q-df)/Q):.3f}')
print(f'Weighted median beta={bm:.6g} bootstrap_se={sem:.6g} p={pm:.4g}')
print(f'MR-Egger slope={model.params[1]:.6g} se={model.bse[1]:.6g} p={model.pvalues[1]:.4g}; intercept={model.params[0]:.6g} se={model.bse[0]:.6g} p={model.pvalues[0]:.4g}')
print('Positive exposure->positive outcome direction',sum(D.by/D.bx>0),'of',len(D))
