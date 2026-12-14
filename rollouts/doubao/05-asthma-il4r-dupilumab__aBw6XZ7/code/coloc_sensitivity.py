import numpy as np, pandas as pd
from scipy import stats
eq=pd.read_csv("eqtl/IL4R_gtexv10_blood.tsv", sep="\t"); eq=eq[eq.type=="SNP"].copy()
for c in ["pvalue","beta","se","maf","position"]: eq[c]=pd.to_numeric(eq[c])
d=np.load("ref/eur_ld_wide.npz")
pos,ref,alt,G=d["pos"],d["ref"],d["alt"],d["G"]
refmap={(int(p),r,a):(i,1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))}
refmap.update({(int(p),a,r):(i,-1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))})
def abf(beta,V,Wp):
    V=np.asarray(V,float); z=np.asarray(beta,float)/np.sqrt(V); r=Wp/(V+Wp)
    return np.sqrt(1-r)*np.exp(0.5*z*z*r)
def run(gwas,z_rare,label):
    gw=pd.read_csv(gwas,sep="\t").rename(columns={"#chrom":"chrom"})
    for c in ["pval","beta","sebeta","af_alt"]: gw[c]=pd.to_numeric(gw[c],errors="coerce")
    gmap={(r.pos,r.ref,r.alt):r for r in gw.itertuples()}
    rows=[]
    for r in eq.itertuples():
        g=gmap.get((r.position,r.ref,r.alt)); fl=1
        if g is None: g=gmap.get((r.position,r.alt,r.ref)); fl=-1
        if g is None: continue
        rows.append(dict(rsid=r.rsid,pos=r.position,ref=r.ref,alt=r.alt,maf=r.maf,
                         beta_eq=r.beta,se_eq=r.se,p_eq=r.pvalue,beta_gw=fl*g.beta,se_gw=fl*g.sebeta,p_gw=g.pval))
    m=pd.DataFrame(rows); m=m[(m.maf>=0.01)]
    w=m[(m.pos>=27310000)&(m.pos<=27325000)&(m.maf>=0.02)].copy().reset_index(drop=True)
    Z=[]
    for k,r in w.iterrows():
        i,fl=refmap[(r.pos,r.ref,r.alt)]; x=G[i].astype(float).copy()
        if fl<0: x=2-x
        Z.append((x-x.mean())/x.std())
    i0,fl0=refmap[(27344903,"G","A")]; x0=G[i0].astype(float); x0=(x0-x0.mean())/x0.std()
    rvec=np.array([np.dot(x0,z)/(len(x0)-1) for z in Z]); r2v=rvec*rvec
    z=w.beta_gw.values/w.se_gw.values
    zc=(z-rvec*z_rare)/np.sqrt(np.clip(1-r2v,1e-6,None)); var=(w.se_gw.values**2)*(1-r2v)
    w["beta_gw_cond"]=zc*np.sqrt(var); w["se_gw_cond"]=np.sqrt(var)
    print(f"\n### {label}: eQTL block n={len(w)}")
    for p12 in [1e-6,1e-5]:
        for W2 in [0.2**2,0.15**2]:
            l1=abf(w.beta_eq,w.se_eq**2,0.15**2); l2=abf(w.beta_gw_cond,w.se_gw_cond**2,W2)
            p1=p2=1e-4
            H=np.array([1,p1*l1.sum(),p2*l2.sum(),p1*p2*(l1.sum()*l2.sum()-(l1*l2).sum()),p12*(l1*l2).sum()])
            PP=H/H.sum()
            print(f"  p12={p12:.0e} W2={W2:.4f}: H3={PP[3]:.3f} H4={PP[4]:.3f} H4/H3={PP[4]/PP[3]:.2f}")
run("gwas/J10_region.tsv", -0.12748/0.0125311, "J10 all asthma")
run("gwas/ALLERG_region.tsv", -0.267567/0.024848, "allergic asthma")
