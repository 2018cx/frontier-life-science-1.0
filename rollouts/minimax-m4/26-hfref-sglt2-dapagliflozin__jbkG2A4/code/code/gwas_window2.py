import os, sys, time
os.environ["HTTPS_PROXY"]="http://127.0.0.1:8900"; os.environ["https_proxy"]="http://127.0.0.1:8900"
import pysam, numpy as np, pandas as pd, json
url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475983/harmonised/GCST90475983.h.tsv.gz"
tb = pysam.TabixFile(url)
hdr = ["chromosome","base_pair_location","effect_allele","other_allele","odds_ratio","standard_error","effect_allele_frequency","p_value","rsid","ci_upper","ci_lower","alt","n","case_af","num_cases","control_af","num_controls","r2","q_pval","i2","direction","hm_coordinate_conversion","hm_code","variant_id"]
def get(region):
    rows=[r.split("\t") for r in tb.fetch(region)]
    d = pd.DataFrame(rows, columns=hdr)
    d["p_value"]=pd.to_numeric(d["p_value"], errors="coerce")
    d["base_pair_location"]=pd.to_numeric(d["base_pair_location"], errors="coerce")
    d["odds_ratio"]=pd.to_numeric(d["odds_ratio"], errors="coerce")
    d["ci_upper"]=pd.to_numeric(d["ci_upper"], errors="coerce"); d["ci_lower"]=pd.to_numeric(d["ci_lower"], errors="coerce")
    d["effect_allele_frequency"]=pd.to_numeric(d["effect_allele_frequency"], errors="coerce")
    d["log_or"]=np.log(d["odds_ratio"]); d["se_log_or"]=(np.log(d["ci_upper"])-np.log(d["ci_lower"]))/(2*1.96)
    return d
t=time.time()
d = get("16:30983002-31983002")
print("SLC5A2 cis window rows:", len(d), "in", round(time.time()-t,1),"s")
i=d["p_value"].idxmin(); r=d.loc[i]
print(f"min p = {r['p_value']:.4g} at chr16:{int(r['base_pair_location']):,} {r['rsid']} OR={r['odds_ratio']:.3f} [{r['ci_lower']:.3f},{r['ci_upper']:.3f}] EAF={r['effect_allele_frequency']:.3f} cases={r['num_cases']} controls={r['num_controls']}")
print("n variants p<1e-5:", int((d["p_value"]<1e-5).sum()), "| p<5e-8:", int((d["p_value"]<5e-8).sum()), "| expected under null (p<1e-5):", round(len(d)*1e-5,2))
print("n variants p<0.05:", int((d["p_value"]<0.05).sum()), "expected:", round(len(d)*0.05,1))
print("min p in gene body:", d[(d.base_pair_location>=31483002)&(d.base_pair_location<=31490860)]["p_value"].min())
d.to_csv("/app/analysis/data/GCST90475983_SLC5A2_cis_parsed.tsv", sep="\t", index=False)
# random 1 Mb windows for an empirical null
rng=np.random.default_rng(42)
chrom_sizes={1:248956422,2:242193529,3:198295559,4:190214555,5:181538259,6:170805979,7:159345973,8:145138636,9:138394717,10:133797422,
             11:135086622,12:133275309,13:114364328,14:107043718,15:101991189,16:90338345,17:83257441,18:80373285,19:58617616,20:64444167,21:46709983,22:50818468}
wins=[]
t=time.time()
for k in range(18):
    c = int(rng.integers(1,23))
    start = int(rng.integers(1, chrom_sizes[c]-1000000))
    try:
        dd = get(f"{c}:{start}-{start+1000000}")
        if len(dd)>200:
            wins.append(dict(chrom=c, start=start, n=len(dd), min_p=float(dd["p_value"].min())))
    except Exception as e:
        print("skip", c, start, str(e)[:60])
print("random windows:", len(wins), "in", round(time.time()-t,1), "s")
mw = pd.DataFrame(wins)
print(mw.describe().to_string())
print("SLC5A2 window: n=%d min_p=%.4g ; random windows median n=%d median min_p=%.4g ; fraction of random windows with min_p <= SLC5A2 min_p: %.3f" %
      (len(d), d["p_value"].min(), mw["n"].median(), mw["min_p"].median(), (mw["min_p"]<=d["p_value"].min()).mean()))
json.dump({"slc5a2": dict(n=len(d), min_p=float(d["p_value"].min()), pos=int(r["base_pair_location"]), rsid=str(r["rsid"])),
           "random":wins}, open("/app/analysis/out/gwas_GCST90475983_SLC5A2.json","w"), indent=1)
