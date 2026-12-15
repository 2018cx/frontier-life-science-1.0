import pandas as pd, numpy as np
df=pd.read_csv("GCST90162626_loci.tsv", sep="\t")
df=df[df.p_value.notna() & (df.p_value>0)]
print("total variants in extracted loci:", len(df))
genes={"SLC5A2":{"chr":16,"start":31483002,"end":31490860},
       "SLC5A1":{"chr":22,"start":32043050,"end":32113029}}
for g,loc in genes.items():
    d=df[df.chromosome==loc["chr"]].copy()
    body=d[(d.base_pair_location>=loc["start"])&(d.base_pair_location<=loc["end"])]
    cis=d[(d.base_pair_location>=loc["start"]-250000)&(d.base_pair_location<=loc["end"]+250000)]
    print("="*72); print(g, f"chr{loc['chr']}:{loc['start']}-{loc['end']} (GRCh38)")
    for name,x in [("gene body",body),("cis ±250kb",cis),("1Mb window",d[(d.base_pair_location>=loc['start']-1e6)&(d.base_pair_location<=loc['end']+1e6)])]:
        if len(x)==0: print(f"  {name}: no variants"); continue
        i=x.p_value.idxmin(); r=x.loc[i]
        print(f"  {name:12s} n={len(x):5d} minP={r.p_value:.3e} at {int(r.base_pair_location)} (beta={r.beta}, SE={r.standard_error}, rsid={r.rsid}); #P<5e-8={int((x.p_value<5e-8).sum())}; median P={x.p_value.median():.3f}")
# global null calibration on extracted chr16/22 background
chi=np.nanmedian((df.beta/df.standard_error)**2)
from scipy import stats
print("median chi2 (both loci):", round(chi,3), "lambda-like inflation:", round(chi/stats.chi2.ppf(0.5,1),3))
# list 10 smallest P overall in SLC5A2 cis
d=df[df.chromosome==16]
cis=d[(d.base_pair_location>=31483002-250000)&(d.base_pair_location<=31490860+250000)].nsmallest(10,"p_value")
print("\nTop 10 SLC5A2 cis variants:"); print(cis[["base_pair_location","rsid","beta","standard_error","p_value","effect_allele","other_allele"]].to_string(index=False))
