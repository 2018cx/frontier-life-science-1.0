import numpy as np, pandas as pd, sys, json

def abf(beta, varbeta, W):
    V=np.asarray(varbeta, float); z=np.asarray(beta,float)/np.sqrt(V)
    r=W/(V+W)
    return np.sqrt(1-r)*np.exp(0.5*z*z*r), z

def coloc_abf(df, W1=0.15**2, W2=0.2**2, p1=1e-4, p2=1e-4, p12=1e-5, label=""):
    d=df.dropna(subset=["beta_eq","se_eq","beta_gw","se_gw"]).copy()
    d=d[(d.maf_eq>=0.01)]
    l1,z1=abf(d.beta_eq, d.se_eq**2, W1)
    l2,z2=abf(d.beta_gw, d.se_gw**2, W2)
    H0=1.0
    H1=p1*l1.sum(); H2=p2*l2.sum()
    H3=p1*p2*(l1.sum()*l2.sum()-(l1*l2).sum())
    H4=p12*(l1*l2).sum()
    H=np.array([H0,H1,H2,H3,H4]); PP=H/H.sum()
    # top SNP for H4
    top=d.iloc[np.argmax(l1*l2)]
    print(f"--- coloc {label}: nSNP={len(d)} ---")
    for h,pp in zip(["H0 no assoc","H1 eQTL only","H2 GWAS only","H3 both, distinct","H4 shared causal"],PP):
        print(f"  PP.{h.split()[0]} = {pp:.4f}")
    print(f"  H4/H3 = {PP[4]/max(PP[3],1e-300):.2f}; top H4 SNP: {top.rsid} p_eq={top.p_eq:.2e} p_gw={top.p_gw:.2e}")
    return {"label":label,"nSNP":int(len(d)),"PP":PP.tolist(),"H4H3":float(PP[4]/max(PP[3],1e-300)),
            "top_snp":top.rsid,"top_p_eq":float(top.p_eq),"top_p_gw":float(top.p_gw)}

m=pd.read_csv("harmonized_IL4R.tsv", sep="\t")
results=[]
# full cis window (gene +-1Mb)
results.append(coloc_abf(m, label="full 26.3-28.4Mb window"))
# eQTL signal window around lead, excluding rare independent missense (>27.345Mb)
sub=m[(m.pos>=27300000)&(m.pos<=27345000)]
results.append(coloc_abf(sub, label="eQTL-focused 27.300-27.345Mb"))
# tighter eQTL block
sub2=m[(m.pos>=27310000)&(m.pos<=27330000)]
results.append(coloc_abf(sub2, label="eQTL core 27.310-27.330Mb"))
# sensitivity: same W for both
print("\n## sensitivity W=0.15^2 for both traits")
coloc_abf(m, W1=0.15**2, W2=0.15**2, label="full window, equal W")
json.dump(results, open("coloc_results.json","w"), indent=1)
