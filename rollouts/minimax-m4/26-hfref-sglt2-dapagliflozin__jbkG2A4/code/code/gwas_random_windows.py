import os, sys, time, json
os.environ["HTTPS_PROXY"]="http://127.0.0.1:8900"; os.environ["https_proxy"]="http://127.0.0.1:8900"
import pysam, numpy as np, pandas as pd
url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475983/harmonised/GCST90475983.h.tsv.gz"
hdr=["chromosome","base_pair_location","effect_allele","other_allele","odds_ratio","standard_error","effect_allele_frequency","p_value","rsid","ci_upper","ci_lower","alt","n","case_af","num_cases","control_af","num_controls","r2","q_pval","i2","direction","hm_coordinate_conversion","hm_code","variant_id"]
rng=np.random.default_rng(7)
chrom_sizes={1:248956422,2:242193529,3:198295559,4:190214555,5:181538259,6:170805979,7:159345973,8:145138636,9:138394717,10:133797422,
             11:135086622,12:133275309,13:114364328,14:107043718,15:101991189,16:90338345,17:83257441,18:80373285,19:58617616,20:64444167,21:46709983,22:50818468}
wins=[]
tb=None
for k in range(30):
    c=int(rng.integers(1,23)); start=int(rng.integers(1,chrom_sizes[c]-1000000))
    for attempt in range(4):
        try:
            if tb is None: tb=pysam.TabixFile(url)
            rows=[r.split("\t") for r in tb.fetch(f"{c}:{start}-{start+1000000}")]
            if len(rows)>200:
                p=[float(r[7]) for r in rows]
                wins.append(dict(chrom=c,start=start,n=len(rows),min_p=float(min(p))))
            break
        except Exception as e:
            tb=None; time.sleep(6)
    time.sleep(2)
    print("done", k, len(wins), flush=True)
json.dump(wins, open("/app/analysis/out/gwas_GCST90475983_random_windows.json","w"), indent=1)
print("windows:", len(wins))
