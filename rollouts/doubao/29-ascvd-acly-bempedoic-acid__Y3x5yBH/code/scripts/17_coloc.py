import pandas as pd, numpy as np, json
from scipy.special import logsumexp
P1,P2,P12=1e-4,1e-4,1e-5
def labf(beta,se,W):
    V=se**2; z=beta/np.sqrt(V); r=W/(V+W)
    return 0.5*(np.log(1-r)+z*z*r)
def coloc(df,b1,s1,b2,s2,W1,W2,tag):
    d=df.dropna(subset=[b1,s1,b2,s2])
    l1=labf(d[b1].values,d[s1].values,W1)
    l2=labf(d[b2].values,d[s2].values,W2)
    ls=np.array([0.0,
        np.log(P1)+logsumexp(l1),
        np.log(P2)+logsumexp(l2),
        np.log(P1)+np.log(P2)+logsumexp(l1+l2),
        np.log(P12)+logsumexp(l1+l2)])
    pp=np.exp(ls-logsumexp(ls))
    # shared causal SNP under H4
    h4w=np.exp(l1+l2-logsumexp(l1+l2))
    top=int(np.argmax(h4w))
    return {"pair":tag,"n_snps":int(len(d)),
            "PP.H0":round(pp[0],4),"PP.H1":round(pp[1],4),"PP.H2":round(pp[2],4),
            "PP.H3":round(pp[3],4),"PP.H4":round(pp[4],4),
            "H4_top_snp":d.iloc[top]["key"],"H4_top_rsid":str(d.iloc[top].get("rsid","")),"H4_top_prob":round(float(h4w[top]),4)}
res={}
for gene in ["ACLY","HMGCR","ALB"]:
    df=pd.read_csv(f"outputs/merged_{gene}.tsv",sep="\t")
    # biallelic SNP only (ref/alt single base), MAF filter on eQTL and CAD af
    snp=df[(df.REF.str.len()==1)&(df.ALT.str.len()==1)].copy()
    common=snp[(snp.eqtl_maf>=0.01)&(snp.cad_af_I9_CORATHER>=0.01)&(snp.ldl_af>=0.01)]
    Wq=0.15**2; Wcc=0.20**2
    runs=[]
    for d2,lab in [(snp,"all_biallelic"),(common,"maf_ge_0.01")]:
        runs.append(coloc(d2,"eqtl_beta","eqtl_se","ldl_beta","ldl_se",Wq,Wq,f"eQTL_vs_LDL[{lab}]"))
        runs.append(coloc(d2,"eqtl_beta","eqtl_se","cad_beta_I9_CORATHER","cad_se_I9_CORATHER",Wq,Wcc,f"eQTL_vs_CAD-CORATHER[{lab}]"))
        runs.append(coloc(d2,"eqtl_beta","eqtl_se","cad_beta_I9_CHD","cad_se_I9_CHD",Wq,Wcc,f"eQTL_vs_CAD-CHD[{lab}]"))
        runs.append(coloc(d2,"ldl_beta","ldl_se","cad_beta_I9_CORATHER","cad_se_I9_CORATHER",Wq,Wcc,f"LDL_vs_CAD-CORATHER[{lab}]"))
        runs.append(coloc(d2,"ldl_beta","ldl_se","cad_beta_I9_CHD","cad_se_I9_CHD",Wq,Wcc,f"LDL_vs_CAD-CHD[{lab}]"))
    res[gene]=runs
    print("====",gene)
    for r in runs: print(f"  {r['pair']:34s} n={r['n_snps']:5d} H4={r['PP.H4']:.4f} H3={r['PP.H3']:.4f} H2={r['PP.H2']:.4f} H1={r['PP.H1']:.4f} top={r['H4_top_snp']}({r['H4_top_prob']})")
json.dump(res, open("outputs/coloc.json","w"), indent=1)
