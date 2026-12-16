import pandas as pd, numpy as np, json, sys
from scipy import stats
P="/app/analysis/data/GCST90654628.h.tsv.gz"
df = pd.read_csv(P, sep="\t", usecols=["chromosome","base_pair_location","effect_allele","other_allele","beta","standard_error","effect_allele_frequency","p_value","rsid","n","variant_id"],
                 dtype={"chromosome":str})
print("variants:", len(df), "chr values:", sorted(df["chromosome"].unique(), key=lambda x:(len(x),x))[:26])
df["p_value"]=pd.to_numeric(df["p_value"], errors="coerce")
df["beta"]=pd.to_numeric(df["beta"], errors="coerce"); df["standard_error"]=pd.to_numeric(df["standard_error"], errors="coerce")
print("p range:", df["p_value"].min(), df["p_value"].max(), "n with p<5e-8:", int((df["p_value"]<5e-8).sum()))
# lambda GC
p = df["p_value"].dropna().values
chi = stats.chi2.isf(p, 1)
lam = np.median(chi)/stats.chi2.ppf(0.5,1)
print("lambda_GC (median chi2/0.455):", round(lam,3))
# top genome-wide hits
top = df.nsmallest(15, "p_value")[["chromosome","base_pair_location","rsid","beta","standard_error","effect_allele_frequency","p_value","n"]]
print("\nTop 15 genome-wide associations:")
print(top.to_string(index=False))
# window analysis
def window(chrom, start, end, label):
    w = df[(df["chromosome"]==str(chrom)) & (df["base_pair_location"]>=start) & (df["base_pair_location"]<=end)]
    if len(w)==0: print(label, "no variants"); return None
    i = w["p_value"].idxmin()
    r = w.loc[i]
    print(f"\n=== {label}: chr{chrom}:{start:,}-{end:,}  n={len(w)} variants ===")
    print(f"    min p = {r['p_value']:.3g} at chr{chrom}:{int(r['base_pair_location']):,} {r['rsid']} beta={r['beta']:.4f} SE={r['standard_error']:.4f} EAF={r['effect_allele_frequency']:.3f}")
    print(f"    n variants with p<1e-5: {int((w['p_value']<1e-5).sum())}; p<5e-8: {int((w['p_value']<5e-8).sum())}; Bonferroni for window (0.05/{len(w)}={0.05/len(w):.2e}): n passing = {int((w['p_value']<0.05/len(w)).sum())}")
    return dict(chrom=chrom,start=start,end=end,n=int(len(w)),min_p=float(r["p_value"]),pos=int(r["base_pair_location"]),rsid=str(r["rsid"]),
                beta=float(r["beta"]),se=float(r["standard_error"]),eaf=float(r["effect_allele_frequency"]),
                n_p1e5=int((w["p_value"]<1e-5).sum()),n_p5e8=int((w["p_value"]<5e-8).sum()))
res={}
res["SLC5A2_cis500k"]=window(16, 31483002-500000, 31483002+500000, "SLC5A2 TSS +/-500 kb")
res["SLC5A2_gene"]=window(16, 31483002, 31490860, "SLC5A2 gene body")
res["SLC5A1_cis500k"]=window(22, 32043050-500000, 32043050+500000, "SLC5A1 TSS +/-500 kb (SGLT1, heart-expressed comparator)")
# empirical null: min p per 1 Mb window across the autosomes
df_a = df[df["chromosome"].isin([str(i) for i in range(1,23)])].copy()
df_a["win"] = df_a["base_pair_location"]//1000000
mins = df_a.groupby(["chromosome","win"])["p_value"].min()
print(f"\nNumber of 1 Mb windows genome-wide: {len(mins)}")
print("Quantiles of window min-p:", np.round(np.quantile(mins, [0.001,0.01,0.05,0.25,0.5,0.75,0.95]),6))
obs = res["SLC5A2_cis500k"]["min_p"]
emp_p = (mins <= obs).mean()
print(f"SLC5A2 window min p = {obs:.3g}; fraction of 1 Mb windows with min p <= that: {emp_p:.4f} (empirical p for 'any signal in the window')")
res["empirical"] = dict(n_windows=int(len(mins)), frac_le= float(emp_p), median_window_minp=float(mins.median()))
json.dump(res, open("/app/analysis/out/gwas_GCST90654628_SLC5A2.json","w"), indent=1, default=str)
mins.to_csv("/app/analysis/out/gwas_GCST90654628_window_minp.tsv", sep="\t")
