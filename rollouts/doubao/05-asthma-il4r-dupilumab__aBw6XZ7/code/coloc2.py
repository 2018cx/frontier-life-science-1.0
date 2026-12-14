import numpy as np, pandas as pd
from scipy import stats
W=pd.read_csv("conditional_IL4R.tsv", sep="\t")
R=np.load("ref/R_window.npy")
def cond_one(beta, se, cond_snp):
    j=W.index[W.rsid==cond_snp][0]
    r=R[:,j]; r2=r*r
    z=beta/se
    zc=(z-r*z[j])/np.sqrt(np.clip(1-r2,1e-6,None))
    var=(se**2)*(1-r2)
    return beta-r*beta[j], np.sqrt(var), 2*stats.norm.sf(abs(zc))
def abf(beta, varbeta, Wp):
    V=np.asarray(varbeta,float); z=np.asarray(beta,float)/np.sqrt(V); r=Wp/(V+Wp)
    return np.sqrt(1-r)*np.exp(0.5*z*z*r)
def coloc(d, W1, W2, label, p1=1e-4,p2=1e-4,p12=1e-5):
    l1=abf(d.beta_eq.values, d.se_eq.values**2, W1)
    l2=abf(d.beta_gw2.values, d.se_gw2.values**2, W2)
    H=np.array([1, p1*l1.sum(), p2*l2.sum(),
                p1*p2*(l1.sum()*l2.sum()-(l1*l2).sum()), p12*(l1*l2).sum()])
    PP=H/H.sum()
    top=d.iloc[np.argmax(l1*l2)]
    print(f"{label}: n={len(d)} PP.H0={PP[0]:.4f} H1={PP[1]:.4f} H2={PP[2]:.4f} H3={PP[3]:.4f} H4={PP[4]:.4f} | top={top.rsid} (pe={top.p_eq:.1e},pg={top.p_gw:.1e})")
    return PP
# condition GWAS only on independent rare missense
b,s,p=cond_one(W.beta_gw.values, W.se_gw.values, "rs144651842")
W["beta_gw2"]=b; W["se_gw2"]=s; W["p_gw2"]=p
print("== coloc after removing rare Ala82Thr signal (single-condition, robust r2<=0.04) ==")
coloc(W, 0.15**2, 0.2**2, "full 27.30-27.37Mb window        ")
core=W[(W.pos>=27310000)&(W.pos<=27325000)].copy()
coloc(core, 0.15**2, 0.2**2, "eQTL block 27.310-27.325Mb     ")
# unconditioned, same restricted windows for comparison
W["beta_gw2"]=W.beta_gw; W["se_gw2"]=W.se_gw
print("\n== unconditioned coloc (reference) ==")
coloc(W, 0.15**2, 0.2**2, "full 27.30-27.37Mb window        ")
coloc(core, 0.15**2, 0.2**2, "eQTL block 27.310-27.325Mb     ")
