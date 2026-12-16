"""Link 1 (FinnGen R13 G6_MIGRAINE): genome-wide QC, locus ranking, and extraction of the CALCA / CALCRL / RAMP1 loci.
Genome build GRCh38; gene coordinates from Ensembl REST lookup files in /app/data/raw/ens_*.json."""
import pandas as pd, numpy as np, json, sys, scipy.stats
fg="/app/data/raw/finngen_R13_G6_MIGRAINE.gz"
genes={}
for g in ["CALCA","CALCRL","RAMP1"]:
    d=json.load(open(f"/app/data/raw/ens_{g}.json")); genes[g]=(d["seq_region_name"],d["start"],d["end"])
W=1_000_000
use=["#chrom","pos","rsids","pval","beta","sebeta","af_alt"]
loci=[]; n=0; nsig=0; chi2med=[]; top=[]
for ch in pd.read_csv(fg,sep="\t",usecols=use,dtype={"#chrom":str,"rsids":str},chunksize=2_000_000):
    ch=ch[ch["pval"]>0]
    n+=len(ch); nsig+=(ch["pval"]<5e-8).sum()
    chi2med.append(ch["pval"].values)  # collect for lambda
    for g,(c,s,e) in genes.items():
        if c=="MT" or True:
            m=(ch["#chrom"]==c)&(ch["pos"]>min(s,e)-W)&(ch["pos"]<max(s,e)+W)
            if m.any(): loci.append(ch[m].assign(gene=g))
    t=ch[ch["pval"]<1e-9]
    if len(t): top.append(t)
loci=pd.concat(loci); loci.to_csv("/app/analysis/tables/link1_finngen_loci_1Mb.csv.gz",index=False)
top=pd.concat(top).sort_values("pval")
# crude genome-wide clumping (lead SNPs >= 1 Mb apart on the same chromosome) to rank loci
top["chrom"]=top["#chrom"]
clumped=[]
for _,r in top.iterrows():
    if all(not(r.chrom==x.chrom and abs(r.pos-x.pos)<1_000_000) for x in clumped): clumped.append(r)
    if len(clumped)>=500: break
cl=pd.DataFrame(clumped)[["chrom","pos","rsids","pval","beta","sebeta","af_alt"]]; cl["rank"]=range(1,len(cl)+1); cl.to_csv("/app/analysis/tables/link1_finngen_top_loci.csv",index=False)
p=np.concatenate(chi2med); lam=np.median(scipy.stats.chi2.ppf(1-p,1))/0.454936423
out={"n_variants":int(n),"n_p_lt_5e-8":int(nsig),"genomic_inflation_lambda_median":float(lam)}
print(json.dumps(out,indent=1))
for g,(c,s,e) in genes.items():
    L=loci[loci.gene==g].sort_values("pval"); r=L.iloc[0]
    d=min(abs(r.pos-s),abs(r.pos-e))
    print(f"{g}: {c}:{s}-{e}  variants within 1Mb: {len(L)}; min p={r.pval:.3g} at {r.rsids} (pos {r.pos}, {d/1000:.1f} kb from gene body), beta={r.beta:.3f} se={r.sebeta:.3f} af={r.af_alt:.3f}; n p<5e-8: {(L.pval<5e-8).sum()}")
print("genome-wide rank of lead SNPs (1Mb-clumped):")
for g in genes:
    L=loci[loci.gene==g].sort_values("pval"); r=L.iloc[0]
    hit=cl[(cl.chrom==r["#chrom"])&(cl.pos==r.pos)]
    print(f"  {g} lead {r.rsids}: rank {int(hit['rank'].iloc[0]) if len(hit) else 'not a clump lead'} of {len(cl)}")
print(cl.head(15).to_string())
