"""Link 1, third dataset: Choquet et al. 2021 multi-ethnic migraine meta-analysis (GCST90000016; 26,052 European cases +
487,214 European controls plus other ancestries; GERA + UKB; GRCh37; columns: chromosome, base_pair_location, variant_id,
effect_allele, other_allele, p_value, odds_ratio). Locus check for CALCA/CALCB, CALCRL, RAMP1 and positive controls."""
import pandas as pd, numpy as np, json
f="/app/data/raw/GCST90000016_buildGRCh37.tsv"
genes={}
for g in ["CALCA","CALCRL","RAMP1"]:
    d=json.load(open(f"/app/data/raw/ens37_{g}.json")); genes[g]=(str(d["seq_region_name"]),d["start"],d["end"])
import glob
def coords(g):
    v=[(r["chrom"][3:],r["txStart"]+1,r["txEnd"]) for f_ in glob.glob("/app/data/raw/ucsc/refGene_hg19_chr*.json") for r in json.load(open(f_))["refGene"] if r["name2"]==g]
    return (v[0][0],min(a for _,a,b in v),max(b for _,a,b in v))
for g in ("CALCB","TRPM8","LRP1"): genes[g]=coords(g)
W=1_000_000; loci=[]; n=0; nsig=0; top=[]
for ch in pd.read_csv(f,sep="\t",dtype={"chromosome":str},chunksize=3_000_000):
    ch=ch[ch.p_value>0]; n+=len(ch); nsig+=(ch.p_value<5e-8).sum()
    for g,(c,s,e) in genes.items():
        m=(ch.chromosome==c)&(ch.base_pair_location>s-W)&(ch.base_pair_location<e+W)
        if m.any(): loci.append(ch[m].assign(gene=g))
    top.append(ch[ch.p_value<1e-10])
L=pd.concat(loci); L.to_csv("/app/analysis/tables/link1_choquet_loci_1Mb.csv.gz",index=False)
T=pd.concat(top).sort_values("p_value"); cl=[]
for _,r in T.iterrows():
    if all(not(r.chromosome==x.chromosome and abs(r.base_pair_location-x.base_pair_location)<1_000_000) for x in cl): cl.append(r)
print("variants",n,"p<5e-8",nsig,"loci with p<1e-10 (1Mb clumped)",len(cl))
for g,(c,s,e) in genes.items():
    for w in (100_000,500_000):
        X=L[(L.gene==g)&(L.base_pair_location>s-w)&(L.base_pair_location<e+w)].sort_values("p_value"); r=X.iloc[0]
        print(f"{g} +-{w//1000}kb: n={len(X)} min p={r.p_value:.3g} {r.variant_id} pos={int(r.base_pair_location)} OR={r.odds_ratio:.3f} ({r.effect_allele}) n(p<5e-8)={(X.p_value<5e-8).sum()}")
    X=L[(L.gene==g)&(L.base_pair_location>s-100_000)&(L.base_pair_location<e+100_000)].sort_values("p_value").head(5)
    print(X[["base_pair_location","variant_id","effect_allele","other_allele","p_value","odds_ratio"]].to_string(index=False))
print("top loci:"); print(pd.DataFrame(cl)[["chromosome","base_pair_location","variant_id","p_value","odds_ratio"]].head(8).to_string(index=False))
