import pandas as pd, numpy as np, json
from math import log, sqrt, pi
cols=['chr','pos','rsid','a1','a2','freq1','beta','se','p','n']
u=pd.read_csv('tin_urate_xdh_region.tsv',sep=r'\s+'); u.columns=cols
g=pd.read_csv('tin_gout_xdh_region.tsv',sep=r'\s+'); g.columns=cols
m=u.merge(g,on='rsid',suffixes=('_u','_g'))
m=m[(m.se_u>0)&(m.se_g>0)].copy()
# align gout to urate effect allele
m['flip']=np.where(m.a1_u.str.lower()==m.a1_g.str.lower(),1.0,-1.0)
m['beta_g']=m.beta_g*m['flip']; m['p_g_align']=m.p_g
print('shared SNPs in XDH window:', len(m))
print('lead urate:', m.sort_values('p_u').iloc[0][['rsid','pos_u','beta_u','p_u']].to_dict())
print('lead gout:', m.sort_values('p_g').iloc[0][['rsid','pos_g','beta_g','p_g']].to_dict())
# sign concordance among strongest 25 urate SNPs
top=m.sort_values('p_u').head(25)
print('sign concordance top25:', float((np.sign(top.beta_u)==np.sign(top.beta_g)).mean()))
# Wakefield approximate Bayes factor
def labf(beta,se,W):
    V=se**2; z=beta/se; z2=z*z
    return 0.5*(log(V/(V+W)) + z2*W/(V+W))
def coloc(d, Wq, Wc, p1=1e-4, p2=1e-4, p12=1e-5):
    abf1=d.apply(lambda r: labf(r.beta_u,r.se_u,Wq),axis=1)
    abf2=d.apply(lambda r: labf(r.beta_g,r.se_g,Wc),axis=1)
    S1=np.exp(abf1).sum(); S2=np.exp(abf2).sum()
    S12=np.exp(abf1+abf2).sum()
    h0=1.0
    h1=p1*S1; h2=p2*S2; h4=p12*S12
    h3=p1*p2*(S1*S2-S12)
    tot=h0+h1+h2+h3+h4
    return dict(PP_H0=h0/tot,PP_H1=h1/tot,PP_H2=h2/tot,PP_H3=h3/tot,PP_H4=h4/tot,
                n_snp=len(d), top_h4_snp=d.iloc[int(np.argmax(abf1+abf2))].rsid)
for Wq,Wc,tag in [(0.04,0.16,'coloc defaults-ish (Wq=.04 Wcc=.16)'),
                  (0.15,0.16,'Wq=.15 sensitivity'),
                  (0.01,0.04,'tight priors')]:
    r=coloc(m,Wq,Wc); print('\n%s'%tag); print({k:(round(v,4) if isinstance(v,float) else v) for k,v in r.items()})
# gout lead within gene
gg=g[(g.pos>=31557187)&(g.pos<=31637581)].sort_values('p')
print('\ngout top within XDH gene:'); print(gg.head(5).to_string(index=False))
m.to_csv('xdh_coloc_input.tsv',sep='\t',index=False)
