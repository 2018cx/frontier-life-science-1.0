import numpy as np,pandas as pd
from scipy.stats import norm
from scipy.special import logsumexp
P='/app/analysis/tables/'
keys=['chr','pos','ref','alt']; traits=['urate','gout','gout2','creatinine']; cols=['beta_EUR','se_EUR','neglog10_pval_EUR','low_confidence_EUR']
ds=[]
for t in traits:
 d=pd.read_csv(P+t+'.tsv',sep='\t');d['pos']=d.pos.astype(int); af=['af_EUR'] if 'af_EUR' in d else ['af_cases_EUR','af_controls_EUR'];d=d[keys+cols+af];d=d.loc[(d.low_confidence_EUR==False)&(d.se_EUR>0)];d=d.drop(columns='low_confidence_EUR').rename(columns=lambda c:t+'_'+c.removesuffix('_EUR') if c not in keys else c);ds.append(d)
z=ds[0]
for d in ds[1:]:z=z.merge(d,on=keys,how='left',validate='one_to_one')
# Approximate Bayes-factor colocalization, single causal variant per trait; shared-site QC, EUR MAF >=1%.
def abf(d,t,w):
 v=d[t+'_se'].to_numpy()**2; b=d[t+'_beta'].to_numpy(); f=w/(v+w);return 0.5*(np.log1p(-f)+f*b*b/v)
def coloc(d,a,b,p12=1e-5):
 p1=p2=1e-4
 x,y=abf(d,a,.15**2),abf(d,b,.2**2)
 xy=logsumexp(x+y); sx=logsumexp(x); sy=logsumexp(y)
 weights=[0,np.log(p1)+sx,np.log(p2)+sy,np.log(p1*p2)+sx+sy+np.log(-np.expm1(xy-sx-sy)),np.log(p12)+xy]
 return np.exp(weights-logsumexp(weights))
def line(r,t):
 b=r[t+'_beta'];s=r[t+'_se'];p=r[t+'_neglog10_pval'];return f'{b:+.5g} (SE {s:.4g}; -log10P {p:.4g})'
ranges=[('XDH extended',2,31000000,31800000),('XDH gene body',2,31557187,31637581),('SLC2A9 region',4,8500000,10800000),('ABCG2 region',4,87000000,90000000)]
for name,c,l,h in ranges:
 a=z.loc[(z.chr==c)&z.pos.between(l,h)&z.urate_af.between(.01,.99)].copy()
 print('\n',name,'urate-tested n',len(a))
 for t in ['urate','gout','gout2','creatinine']:
  r=a.loc[a[t+'_neglog10_pval'].idxmax()];print('lead',t,f"{r.chr}:{r.pos}:{r.ref}:{r.alt}",f'ALT af {r.urate_af:.4f}', ' | '.join(k+' '+line(r,k) for k in traits));
 for t in ['gout','gout2']:
  d=a.dropna(subset=['urate_se',t+'_se']);print('coloc',t,len(d),'H0,H1,H2,H3,H4',*[np.round(coloc(d,'urate',t,p),4) for p in (1e-6,1e-5,1e-4)])
