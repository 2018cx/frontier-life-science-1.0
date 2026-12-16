"""Link 1 (UK Biobank GWAS GCST90468142, 394,626 Europeans, GRCh37): same locus analysis as for FinnGen."""
import pandas as pd, numpy as np, json, scipy.stats
f="/app/data/raw/GCST90468142.tsv.gz"
genes={g:None for g in ["CALCA","CALCRL","RAMP1"]}
for g in genes:
    d=json.load(open(f"/app/data/raw/ens37_{g}.json")); genes[g]=(str(d["seq_region_name"]),d["start"],d["end"])
W=1_000_000; loci=[]; n=0; nsig=0; pv=[]; top=[]
use=["chromosome","base_pair_location","rs_id","p_value","beta","standard_error","effect_allele_frequency","effect_allele","other_allele"]
for ch in pd.read_csv(f,sep="\t",usecols=use,dtype={"chromosome":str,"rs_id":str},chunksize=2_000_000):
    ch=ch[ch["p_value"]>0]; n+=len(ch); nsig+=(ch["p_value"]<5e-8).sum(); pv.append(ch["p_value"].values)
    for g,(c,s,e) in genes.items():
        m=(ch["chromosome"]==c)&(ch["base_pair_location"]>s-W)&(ch["base_pair_location"]<e+W)
        if m.any(): loci.append(ch[m].assign(gene=g))
    t=ch[ch["p_value"]<1e-9]
    if len(t): top.append(t)
loci=pd.concat(loci); loci.to_csv("/app/analysis/tables/link1_ukb_loci_1Mb.csv.gz",index=False)
top=pd.concat(top).sort_values("p_value"); clumped=[]
for _,r in top.iterrows():
    if all(not(r.chromosome==x.chromosome and abs(r.base_pair_location-x.base_pair_location)<1_000_000) for x in clumped): clumped.append(r)
    if len(clumped)>=500: break
cl=pd.DataFrame(clumped)[["chromosome","base_pair_location","rs_id","p_value","beta","standard_error","effect_allele_frequency"]]; cl["rank"]=range(1,len(cl)+1)
cl.to_csv("/app/analysis/tables/link1_ukb_top_loci.csv",index=False)
p=np.concatenate(pv); lam=np.median(scipy.stats.chi2.ppf(1-p,1))/0.454936423
print(json.dumps({"n_variants":int(n),"n_p_lt_5e-8":int(nsig),"lambda_median":float(lam),"n_loci_p_lt_1e-9_clumped":int(len(cl))}))
for g,(c,s,e) in genes.items():
    for w in (100_000,1_000_000):
        L=loci[(loci.gene==g)&(loci.base_pair_location>s-w)&(loci.base_pair_location<e+w)].sort_values("p_value"); r=L.iloc[0]
        print(f"{g} ±{w//1000}kb (GRCh37 {c}:{s}-{e}): n={len(L)} min p={r.p_value:.3g} {r.rs_id} pos={int(r.base_pair_location)} beta={r.beta:.3f} se={r.standard_error:.3f} eaf={r.effect_allele_frequency:.3f} n(p<5e-8)={(L.p_value<5e-8).sum()}")
    L=loci[(loci.gene==g)&(loci.base_pair_location>s-100_000)&(loci.base_pair_location<e+100_000)].sort_values("p_value").head(6)
    print(L[["base_pair_location","rs_id","effect_allele","other_allele","p_value","beta","standard_error","effect_allele_frequency"]].to_string(index=False))
print(cl.head(12).to_string())
