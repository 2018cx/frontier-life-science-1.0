import numpy as np, pandas as pd
from scipy.special import logsumexp

def labf(beta, se, W):
    V=se**2; z=beta/se
    return 0.5*(np.log(V/(V+W)) + (z*z)*W/(V+W))

def coloc(d1, d2, p1=1e-4, p2=1e-4, p12=1e-5):
    l1=labf(d1.beta.values, d1.se.values, W=0.2**2)
    l2=labf(d2.beta.values, d2.se.values, W=0.15**2)
    S1=logsumexp(l1); S2=logsumexp(l2); L12=logsumexp(l1+l2)
    logs=np.array([0.0, np.log(p1)+S1, np.log(p2)+S2,
                   np.log(p1)+np.log(p2)+np.log(max(np.exp(S1+S2)-np.exp(L12),1e-300)),
                   np.log(p12)+L12])
    P=np.exp(logs-logsumexp(logs))
    return dict(zip(['PP.H0','PP.H1','PP.H2','PP.H3','PP.H4'],np.round(P,6)), nsnps=len(l1))

if __name__=='__main__':
    rng=np.random.default_rng(2); se=np.full(100,0.05)
    b1=np.full(100,0.0); b2=np.full(100,0.0)
    b1+=rng.normal(0,0.02,100); b2+=rng.normal(0,0.02,100); b1[10]+=0.3; b2[70]+=0.3
    print('distinct:',coloc(pd.DataFrame({'beta':b1,'se':se}),pd.DataFrame({'beta':b2,'se':se})))
    b1=np.full(100,0.0); b2=np.full(100,0.0); b1+=rng.normal(0,0.02,100); b2+=rng.normal(0,0.02,100); b1[40]+=0.3; b2[40]+=0.3
    print('shared  :',coloc(pd.DataFrame({'beta':b1,'se':se}),pd.DataFrame({'beta':b2,'se':se})))
    b1=np.full(100,0.0); b2=np.full(100,0.0); b1+=rng.normal(0,0.02,100); b2+=rng.normal(0,0.02,100)
    print('null    :',coloc(pd.DataFrame({'beta':b1,'se':se}),pd.DataFrame({'beta':b2,'se':se})))
