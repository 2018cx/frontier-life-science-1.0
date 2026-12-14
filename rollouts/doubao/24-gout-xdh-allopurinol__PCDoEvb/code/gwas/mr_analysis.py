import pandas as pd, numpy as np, json
def load(p, cols):
    d=pd.read_csv(p, sep=r'\s+'); d.columns=cols; return d
cols=['chr','pos','rsid','a1','a2','freq1','beta','se','p','n']
exp=load('tin_urate_instruments.tsv', cols)
out=load('tin_gout_instruments.tsv', cols)
m=exp.merge(out, on='rsid', suffixes=('_x','_y'))
print('merged instruments:', len(m))
# harmonize: effect allele exposure = a1_x; align outcome alleles
def harmonize(r):
    ax1,ax2,ay1,ay2=r.a1_x.lower(),r.a2_x.lower(),r.a1_y.lower(),r.a2_y.lower()
    if {ax1,ax2}!={ay1,ay2}: return np.nan
    flip = 1.0 if ax1==ay1 else -1.0
    return flip
m['flip']=m.apply(harmonize,axis=1)
m=m.dropna(subset=['flip'])
pal=set(['a','t','c','g'])
m['palin']=m.apply(lambda r: {r.a1_x.lower(),r.a2_x.lower()} in ({'a','t'},{'c','g'}),axis=1)
print('palindromic (flagged):', m.palin.sum())
m['by_align']=m.beta_y*m.flip; m['sey_align']=m.se_y
m['ratio']=m.by_align/m.beta_x
m['se_ratio']=np.sqrt((m.sey_align/m.beta_x)**2 + (m.by_align*m.se_x/m.beta_x**2)**2)
# IVW fixed effect
w=1/m.se_ratio**2
ivw=np.sum(w*m.ratio)/np.sum(w); se_ivw=np.sqrt(1/np.sum(w))
z=ivw/se_ivw
from math import erf, sqrt
p2=lambda z: 2*(1-0.5*(1+erf(abs(z)/sqrt(2))))
print(f'\nIVW (Wald-ratio, fixed effects): theta={ivw:.4f} SE={se_ivw:.4f} z={z:.2f} p={p2(z):.2e}')
print('  interpretation: gout log-OR per 1-unit increase in urate GWAS effect scale; OR per unit=%.3f'%np.exp(ivw))
# MR-Egger
x=m.beta_x.values; y=m.by_align.values; ww=(1/m.sey_align**2).values
W=np.diag(ww); X=np.column_stack([np.ones(len(x)),x])
B=np.linalg.solve(X.T@W@X, X.T@W@y)
res=y-X@B; sig2=max(1, np.sum(ww*res**2)/(len(x)-2))
covb=np.linalg.inv(X.T@W@X)*sig2
zb=B[1]/np.sqrt(covb[1,1]); zi=B[0]/np.sqrt(covb[0,0])
print(f'MR-Egger: slope={B[1]:.4f} (p={p2(zb):.2e}), intercept={B[0]:.4f} (p={p2(zi):.2e})')
# weighted median
ratios=np.sort(m.ratio.values); ws=np.sort(w); cum=np.cumsum(ws)/ws.sum()
wm=ratios[np.searchsorted(cum,0.5)]
print('weighted median theta=%.4f'%wm)
# leave-one-out
loo=[]
for i in range(len(m)):
    ww2=np.delete(w,i); rr=np.delete(m.ratio.values,i)
    loo.append(np.sum(ww2*rr)/np.sum(ww2))
print('LOO theta range: %.4f to %.4f'%(min(loo),max(loo)))
# XDH subthreshold lead SNP Wald (best within-gene urate SNP)
xdh=load('tin_urate_xdh_region.tsv',cols)
g=xdh[(xdh.pos>=31557187)&(xdh.pos<=31637581)].sort_values('p')
lead=g.iloc[0]
gout=load('tin_gout_xdh_region.tsv',cols)
gl=gout[gout.rsid==lead.rsid]
if len(gl):
    r=gl.iloc[0]
    flip=1.0 if lead.a1.lower()==r.a1.lower() else -1.0
    by=r.beta*flip
    print(f"\nXDH subthreshold lead {lead.rsid} (hg19 {lead.pos}): urate beta={lead.beta} p={lead.p:.2e}; gout beta(aligned)={by:.4f} se={r.se:.4f} p={r.p:.2e}; Wald={by/lead.beta:.4f}")
m.to_csv('mr_harmonized.tsv',sep='\t',index=False)
res=dict(ivw=dict(theta=ivw,se=se_ivw,z=z,p=p2(z),or_per_unit=np.exp(ivw),n_snp=len(m)),
         egger=dict(slope=B[1],slope_p=p2(zb),intercept=B[0],intercept_p=p2(zi)),
         weighted_median=wm, loo_min=min(loo), loo_max=max(loo))
json.dump(res,open('mr_results.json','w'),indent=1)
