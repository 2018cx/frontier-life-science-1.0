import numpy as np, pandas as pd
from scipy import stats
eq=pd.read_csv("eqtl/IL4R_gtexv10_blood.tsv", sep="\t")
eq=eq[eq.type=="SNP"].copy()
for c in ["pvalue","beta","se","maf","position"]: eq[c]=pd.to_numeric(eq[c])

def wald(gwas_file, label):
    gw=pd.read_csv(gwas_file, sep="\t").rename(columns={"#chrom":"chrom"})
    for c in ["pval","beta","sebeta","af_alt"]: gw[c]=pd.to_numeric(gw[c],errors="coerce")
    gmap={(r.pos,r.ref,r.alt):r for r in gw.itertuples()}
    rows=[]
    for r in eq.itertuples():
        g=gmap.get((r.position,r.ref,r.alt)); flip=1
        if g is None:
            g=gmap.get((r.position,r.alt,r.ref)); flip=-1
        if g is None: continue
        rows.append(dict(rsid=r.rsid,pos=r.position,ref=r.ref,alt=r.alt,maf=r.maf,beta_eq=r.beta,se_eq=r.se,p_eq=r.pvalue,
                         beta_gw=flip*g.beta,se_gw=g.sebeta,p_gw=g.pval,af=flip*g.af_alt))
    m=pd.DataFrame(rows); m=m[(m.maf>=0.01)&(m.af.abs()>=0.01)&(m.af.abs()<=0.99)]
    inst=pd.read_csv("eqtl/independent_instruments.tsv", sep="\t")
    print(f"\n===== {label} =====")
    R=[]
    for r in inst.itertuples():
        x=m[m.rsid==r.rsid]
        if not len(x): continue
        x=x.iloc[0]
        ratio=x.beta_gw/x.beta_eq
        se=np.sqrt((x.se_gw/x.beta_eq)**2+(x.beta_gw*x.se_eq/x.beta_eq**2)**2)
        z=ratio/se; p=2*stats.norm.sf(abs(z))
        R.append((r.rsid,x.p_eq,x.p_gw,ratio,se,z,p))
    R=pd.DataFrame(R,columns=["rsid","p_eq","p_gw","ratio","se","z","p"])
    print(R.to_string(index=False))
    w=1/R.se**2; ivw=(w*R.ratio).sum()/w.sum()
    print(f"IVW k={len(R)}: {ivw:.4f} se {np.sqrt(1/w.sum()):.4f} p={2*stats.norm.sf(abs(ivw/np.sqrt(1/w.sum()))):.3e}")
    r0=R.iloc[0]; print(f"lead Wald: {r0.ratio:.4f} ({r0.se:.4f}) p={r0.p:.3e}")
    return m

m1=wald("gwas/J10_region.tsv","J10 asthma (59,100 cases)")
m2=wald("gwas/ALLERG_region.tsv","allergic asthma (13,450 cases)")

# ---- colocalization with GWAS conditioned on rare missense (LD from 1KG EUR) ----
d=np.load("ref/eur_ld_wide.npz")
pos,ref,alt,G=d["pos"],d["ref"],d["alt"],d["G"]
refmap={(int(p),r,a):(i,1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))}
refmap.update({(int(p),a,r):(i,-1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))})
def gid(p,r,a):
    h=refmap.get((p,r,a))
    if h is None: return None
    i,fl=h; return i,fl

def abf(beta, varbeta, Wp):
    V=np.asarray(varbeta,float); z=np.asarray(beta,float)/np.sqrt(V); r=Wp/(V+Wp)
    return np.sqrt(1-r)*np.exp(0.5*z*z*r)
def coloc(d,W1,W2,label,p1=1e-4,p2=1e-4,p12=1e-5):
    l1=abf(d.beta_eq.values,d.se_eq.values**2,W1); l2=abf(d.beta_gw.values,d.se_gw.values**2,W2)
    H=np.array([1,p1*l1.sum(),p2*l2.sum(),p1*p2*(l1.sum()*l2.sum()-(l1*l2).sum()),p12*(l1*l2).sum()])
    PP=H/H.sum(); top=d.iloc[np.argmax(l1*l2)]
    print(f"{label}: n={len(d)} H0={PP[0]:.3f} H1={PP[1]:.3f} H2={PP[2]:.3f} H3={PP[3]:.3f} H4={PP[4]:.3f} top={top.rsid}")
    return PP

for m,tag in [(m1,"J10"),(m2,"ALLERG")]:
    w=m[(m.pos>=27300000)&(m.pos<=27370000)&(m.maf>=0.02)].copy().reset_index(drop=True)
    # build aligned dosage matrix
    Z=[]; keep=[]
    for k,r in w.iterrows():
        h=gid(r["pos"],r["ref"],r["alt"])
        if h is None: continue
        i,fl=h; x=G[i].astype(float).copy()
        if fl<0: x=2-x
        if x.std()<1e-9: continue
        Z.append((x-x.mean())/x.std()); keep.append(k)
    w=w.loc[keep].reset_index(drop=True); Rm=np.corrcoef(np.array(Z))
    # condition GWAS on rs144651842 (present in 1KG; use its r vector even though not an eQTL SNP)
    h=gid(27344903,"G","A")
    x0=G[h[0]].astype(float); x0=(x0-x0.mean())/x0.std()
    rvec=np.array([np.dot(x0,z)/(len(x0)-1) for z in Z])
    z=w.beta_gw.values/w.se_gw.values
    zc=(z-rvec*z[np.argmin(np.abs(w.pos-27344903))] if (w.pos==27344903).any() else z)
    # rs144651842 missing from eQTL set -> approximate its z via FinnGen marginal directly
    z_rare=-0.12748/0.0125311 if tag=="J10" else -0.267567/0.024848
    r2v=rvec*rvec
    zc=(z-rvec*z_rare)/np.sqrt(np.clip(1-r2v,1e-6,None))
    var=(w.se_gw.values**2)*(1-r2v)
    w["beta_gw"]=zc*np.sqrt(var); w["se_gw"]=np.sqrt(var)
    print(f"\n== {tag} coloc after conditioning GWAS on Ala82Thr (r2<=0.04 to eQTL block) ==")
    coloc(w,0.15**2,0.2**2,"27.30-27.37Mb conditioned      ")
    core=w[(w.pos>=27310000)&(w.pos<=27325000)].copy()
    coloc(core,0.15**2,0.2**2,"eQTL block 27.310-27.325Mb    ")
