"""Link 1, gene level: self-contained gene-based statistics and competitive gene-set test for the CGRP pathway.
Per gene (refGene symbol, gene body +/-10 kb, all isoforms merged): Simes combination of SNP p-values and mean chi^2.
Per set: mean(-log10 Simes p) compared with 20,000 random gene sets matched on SNP-count deciles.
usage: link1_geneset.py finngen|ukb"""
import sys, json, glob, numpy as np, pandas as pd
which=sys.argv[1]
build={"finngen":"hg38","ukb":"hg19"}[which]
# ---- genes
genes=[]
for f in glob.glob(f"/app/data/raw/ucsc/refGene_{build}_chr*.json"):
    for r in json.load(open(f))["refGene"]:
        genes.append((r["chrom"],r["name2"],r["txStart"]+1,r["txEnd"]))
G=pd.DataFrame(genes,columns=["chrom","gene","start","end"])
G=G[G.chrom.isin([f"chr{i}" for i in range(1,23)])].groupby(["chrom","gene"],as_index=False).agg(start=("start","min"),end=("end","max"))
G["start"]=G.start.astype(int)-10_000; G["end"]=G.end.astype(int)+10_000
# ---- stream GWAS
chi={}; nsnps=0
def add(df,poscol,pcol,bcol,secol,chrcol):
    global nsnps
    for chrom,sub in df.groupby(chrcol,sort=False):
        pos=sub[poscol].values; p=sub[pcol].values
        z=(sub[bcol].values/sub[secol].values).astype(np.float64)
        ok=np.isfinite(p)&(p>0)&(p<1)&np.isfinite(z)
        pos,p,z=pos[ok],p[ok],z[ok]
        nsnps+=len(pos)
        o=np.argsort(pos,kind="stable"); pos,z,p=pos[o],z[o],p[o]
        gg=G[G.chrom==chrom]
        lo=np.searchsorted(pos,gg.start.values,"left"); hi=np.searchsorted(pos,gg.end.values,"right")
        for g,a,b in zip(gg.gene.values,lo,hi):
            if b>a:
                chi.setdefault(g,[]).append((p[a:b],z[a:b]*z[a:b]))
if which=="finngen":
    use=["#chrom","pos","pval","beta","sebeta"]
    for ch in pd.read_csv("/app/data/raw/finngen_R13_G6_MIGRAINE.gz",sep="\t",usecols=use,dtype={"#chrom":str},chunksize=3_000_000):
        ch=ch.rename(columns={"#chrom":"chrom"}); ch["chrom"]="chr"+ch.chrom; add(ch,"pos","pval","beta","sebeta","chrom")
else:
    use=["chromosome","base_pair_location","p_value","beta","standard_error"]
    for ch in pd.read_csv("/app/data/raw/GCST90468142.tsv.gz",sep="\t",usecols=use,dtype={"chromosome":str},chunksize=3_000_000):
        ch=ch.rename(columns={"chromosome":"chrom"}); ch["chrom"]="chr"+ch.chrom; add(ch,"base_pair_location","p_value","beta","standard_error","chrom")
rows=[]
for g,v in chi.items():
    p=np.concatenate([x[0] for x in v]); x2=np.concatenate([x[1] for x in v])
    ps=np.sort(p); n=len(ps); simes=np.min(n*ps/np.arange(1,n+1))
    rows.append((g,n,simes,x2.mean(),np.median(x2)))
R=pd.DataFrame(rows,columns=["gene","n_snp","simes_p","mean_chi2","median_chi2"]).set_index("gene").sort_values("n_snp")
R["neglog10_simes"]=-np.log10(R.simes_p)
R["bin"]=pd.qcut(np.log10(R.n_snp),10,labels=False,duplicates="drop")
R.to_csv(f"/app/analysis/tables/link1_{which}_gene_stats.csv.gz")
print(which,"genes with SNPs:",len(R),"SNPs (autosomes):",nsnps)
sets={
 "CGRP_core":["CALCA","CALCB","CALCRL","RAMP1"],
 "CGRP_core_no_ligands":["CALCRL","RAMP1"],
 "CALCRL_family_controls":["CALCR","RAMP2","RAMP3","ADM","ADM2","IAPP"],
 "CRH_family_controls":["CRH","CRHR1","CRHR2","UCN","UCN2","UCN3"],
 "positive_control_migraine_loci":["TRPM8","PRDM16","MEF2D","LRP1","FHL5","TCF4","ASTN2","PHACTR1"],
}
rng=np.random.default_rng(20261214)
res=[]
for name,gs in sets.items():
    gs=[g for g in gs if g in R.index]
    obs=R.loc[gs,"neglog10_simes"].mean()
    bins=R.loc[gs,"bin"].values
    null=np.empty(20000)
    pool={b:R.index[R.bin==b] for b in np.unique(bins)}
    for i in range(20000):
        samp=rng.choice(len(gs),len(gs),replace=False)  # placeholder to keep loop simple
        pick=[]
        for b in bins:
            idx=pool[b]; pick.append(idx[rng.integers(len(idx))])
        null[i]=R.loc[pick,"neglog10_simes"].mean()
    pemp=(1+(null>=obs).sum())/(1+len(null))
    res.append((name,len(gs),obs,pemp,np.percentile(null,95),np.mean(null)))
    print(f"{which} set={name} k={len(gs)} genes={gs} mean(-log10 Simes p)={obs:.3f} empirical p={pemp:.4f} null mean={np.mean(null):.3f} null 95%={np.percentile(null,95):.3f}")
    for g in gs: print(f"    {g}: n_snp={int(R.loc[g,'n_snp'])} Simes p={R.loc[g,'simes_p']:.3g} mean chi2={R.loc[g,'mean_chi2']:.3f}")
pd.DataFrame(res,columns=["set","k","stat","empirical_p","null95","null_mean"]).to_csv(f"/app/analysis/tables/link1_{which}_geneset.csv",index=False)
print("top 15 genes by Simes p:"); print(R.sort_values("simes_p").head(15)[["n_snp","simes_p","mean_chi2"]].to_string())
for g in ["CALCA","CALCB","CALCRL","RAMP1","RAMP2","RAMP3","CALCR"]:
    if g in R.index:
        r=R.loc[g]; print(f"rank {g}: Simes p={r.simes_p:.3g}, genome rank {int((R.simes_p<r.simes_p).sum())+1} of {len(R)}")
