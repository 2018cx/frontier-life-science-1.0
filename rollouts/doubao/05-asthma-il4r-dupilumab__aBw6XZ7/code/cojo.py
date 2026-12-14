import numpy as np, pandas as pd
m=pd.read_csv("harmonized_IL4R.tsv", sep="\t")
d=np.load("ref/eur_ld_wide.npz")
pos,ref,alt,G=d["pos"],d["ref"],d["alt"],d["G"]
refmap={(int(p),r,a):(i,1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))}
refmap.update({(int(p),a,r):(i,-1) for i,(p,r,a) in enumerate(zip(pos,ref,alt))})

# window covering eQTL block + missense haplotypes
w=m[(m.pos>=27300000)&(m.pos<=27370000)&(m.maf_eq>=0.02)].copy()
ids=[]; dos=[]
for r in w.itertuples():
    hit=refmap.get((r.pos,r.ref,r.alt))
    if hit is None: continue
    i,flip=hit
    x=G[i].astype(float).copy()
    if flip<0: x=2-x
    if x.std()<1e-9: continue
    ids.append(r.rsid); dos.append((x-x.mean())/x.std())
W=w[w.rsid.isin(ids)].reset_index(drop=True)
Z=np.array(dos)  # standardized genotypes, variants x samples
R=np.corrcoef(Z)
print("joint SNP set:", len(W))

def cond_stats(beta, se, cond_snps):
    z=beta/se
    idx=[W.index[W.rsid==s][0] for s in cond_snps if s in set(W.rsid)]
    allidx=np.arange(len(W))
    Rcc=R[np.ix_(idx,idx)]+np.eye(len(idx))*1e-6
    Ric=R[np.ix_(allidx,idx)]
    Rinv=np.linalg.inv(Rcc)
    bC=beta[idx]; zC=z[idx]
    b_cond=beta - Ric@Rinv@bC
    denom=1-np.einsum("ij,jk,ki->i", Ric, Rinv, Ric.T)
    var_cond=(se**2)*np.clip(denom,1e-6,None)
    z_cond=(z - Ric@Rinv@zC)/np.sqrt(np.clip(denom,1e-6,None))
    from scipy import stats
    p_cond=2*stats.norm.sf(np.abs(z_cond))
    return b_cond, np.sqrt(var_cond), p_cond

bg=W.beta_gw.values; sg=W.se_gw.values
# condition GWAS on the two missense signals: rare Ala82Thr + common I75Val
b2,s2,p2=cond_stats(bg,sg,["rs144651842","rs1805010"])
W["beta_gw_cond"]=b2; W["se_gw_cond"]=s2; W["p_gw_cond"]=p2
show=["rs6498011","rs7187471","rs12927172","rs1805010","rs144651842","rs2283563","rs3024560"]
print("\nGWAS marginal vs conditioned on [rs144651842 + rs1805010]:")
print(W[W.rsid.isin(show)][["rsid","pos","p_gw","p_gw_cond","beta_gw","beta_gw_cond"]].sort_values("pos").to_string(index=False))
n_sig=(W.p_gw_cond<5e-8).sum()
print(f"\nSNPs with conditional GWAS p<5e-8: {n_sig}; min cond p={W.p_gw_cond.min():.2e} at {W.loc[W.p_gw_cond.idxmin(),'rsid']}")
# single-condition checks
for cs in [["rs144651842"],["rs1805010"]]:
    _,_,pc=cond_stats(bg,sg,cs)
    lead_p=pc[W.index[W.rsid=='rs6498011'][0]]
    print(f"condition GWAS on {cs}: rs6498011 cond p={lead_p:.2e}")
# eQTL: condition on its own lead -> should flatten
be=W.beta_eq.values; se=W.se_eq.values
_,_,pe=cond_stats(be,se,["rs6498011"])
print(f"eQTL min p after conditioning on its lead: {pe.min():.2e} (marginal min {W.p_eq.min():.2e})")
W.to_csv("conditional_IL4R.tsv", sep="\t", index=False)
np.save("ref/R_window.npy", R)
