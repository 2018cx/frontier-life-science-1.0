import numpy as np, pandas as pd
from scipy import stats

eq=pd.read_csv("eqtl/IL4R_gtexv10_blood.tsv", sep="\t")
gw=pd.read_csv("gwas/J10_region.tsv", sep="\t")
gw=gw.rename(columns={"#chrom":"chrom"})
for c in ["pval","beta","sebeta","af_alt"]: gw[c]=pd.to_numeric(gw[c], errors="coerce")
eq=eq[eq.type=="SNP"].copy()
for c in ["pvalue","beta","se","maf","position"]: eq[c]=pd.to_numeric(eq[c])

# harmonize on position + alleles (both GRCh38); allow strand-agnostic simple flip for A/T,C/G SNPs by ref/alt match or swap
def key(p,r,a): return (int(p),r,a)
gw_map={(r.pos,r.ref,r.alt):r for r in gw.itertuples()}
rows=[]
for r in eq.itertuples():
    k1=(r.position,r.ref,r.alt); k2=(r.position,r.alt,r.ref)
    g=gw_map.get(k1)
    flip=1
    if g is None:
        g=gw_map.get(k2); flip=-1
    if g is None: continue
    rows.append(dict(rsid=r.rsid, pos=r.position, ref=r.ref, alt=r.alt,
                     maf_eq=r.maf, af_alt_gw=g.af_alt,
                     beta_eq=r.beta, se_eq=r.se, p_eq=r.pvalue,
                     beta_gw=flip*g.beta, se_gw=g.sebeta, p_gw=g.pval,
                     gwas_rsid=g.rsids, flipped=flip<0))
m=pd.DataFrame(rows)
m=m[(m.maf_eq>=0.01)&(m.af_alt_gw>=0.01)&(m.af_alt_gw<=0.99)].copy()
print("harmonized SNPs:", len(m))

# LD with lead eQTL SNP using 1KG EUR wide matrix
d=np.load("ref/eur_ld_wide.npz")
pos,ref,alt,G=d["pos"],d["ref"],d["alt"],d["G"]
refmap={(int(p),r,a):i for i,(p,r,a) in enumerate(zip(pos,ref,alt))}
def gid(p,r,a):
    return refmap.get((int(p),r,a), refmap.get((int(p),a,r)))
lead=m.sort_values("p_eq").iloc[0]
li=gid(lead.pos,lead.ref,lead.alt)
def r2_to(row):
    i=gid(row.pos,row.ref,row.alt)
    if i is None or li is None: return np.nan
    x=G[li]-G[li].mean(); y=G[i]-G[i].mean()
    return ((x*y).sum()/np.sqrt((x*x).sum()*(y*y).sum()))**2
m["r2_to_lead_eqtl"]=m.apply(r2_to, axis=1)
m.to_csv("harmonized_IL4R.tsv", sep="\t", index=False)

print("\nLead eQTL SNP:", lead.rsid, f"pos={lead.pos}", f"eQTL p={lead.p_eq:.2e}", f"GWAS p={lead.p_gw:.2e}")
# MR on independent instruments
inst=pd.read_csv("eqtl/independent_instruments.tsv", sep="\t")
print("\n=== MR (Wald ratio per independent instrument, alt allele aligned) ===")
res=[]
for r in inst.itertuples():
    x=m[m.rsid==r.rsid]
    if not len(x): print(r.rsid, "not in harmonized set"); continue
    x=x.iloc[0]
    ratio=x.beta_gw/x.beta_eq
    se_ratio=np.sqrt((x.se_gw/x.beta_eq)**2 + (x.beta_gw*x.se_eq/x.beta_eq**2)**2)
    z=ratio/se_ratio; p=2*stats.norm.sf(abs(z))
    res.append((r.rsid,x.beta_eq,x.se_eq,x.p_eq,x.beta_gw,x.se_gw,x.p_gw,ratio,se_ratio,z,p))
R=pd.DataFrame(res, columns=["rsid","beta_eq","se_eq","p_eq","beta_gw","se_gw","p_gw","MR_ratio","MR_se","z","p"])
print(R.to_string(index=False))
# IVW
w=1/(R.MR_se**2); ivw=(w*R.MR_ratio).sum()/w.sum(); ivw_se=np.sqrt(1/w.sum())
print(f"\nIVW (k={len(R)}): ratio={ivw:.4f} se={ivw_se:.4f} p={2*stats.norm.sf(abs(ivw/ivw_se)):.3e}")
# lead-only
r0=R.iloc[0]
print(f"Lead-only Wald: ratio={r0.MR_ratio:.4f} ({r0.MR_se:.4f}), p={r0.p:.3e}")
# coding variants status
print("\n=== coding variants in harmonized data ===")
print(m[m.rsid.isin(["rs1805010","rs1805015","rs1801275","rs144651842"])][["rsid","pos","maf_eq","beta_eq","se_eq","p_eq","beta_gw","se_gw","p_gw","r2_to_lead_eqtl"]].to_string(index=False))
R.to_csv("mr_results.tsv", sep="\t", index=False)
