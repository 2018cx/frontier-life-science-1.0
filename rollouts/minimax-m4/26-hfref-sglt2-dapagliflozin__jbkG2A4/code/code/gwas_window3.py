import os, sys, time
os.environ["HTTPS_PROXY"]="http://127.0.0.1:8900"; os.environ["https_proxy"]="http://127.0.0.1:8900"
import pysam, numpy as np, pandas as pd, json
urls = {
 "GCST90480182":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90480001-GCST90481000/GCST90480182/harmonised/GCST90480182.h.tsv.gz",
 "GCST90475983":"https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475983/harmonised/GCST90475983.h.tsv.gz",
}
import gzip, itertools, zlib
def header_of(url):
    import net, requests
    r = requests.get(url, headers={"User-Agent":"research","Range":"bytes=0-40000"}, timeout=60)
    d=zlib.decompressobj(16+zlib.MAX_WBITS)
    return d.decompress(r.content).decode(errors="ignore").split("\n")[0].split("\t")
out={}
for acc,url in urls.items():
    hdr = header_of(url)
    tb = pysam.TabixFile(url)
    def get(region):
        rows=[r.split("\t") for r in tb.fetch(region)]
        d=pd.DataFrame(rows, columns=hdr)
        for c in ["p_value","base_pair_location","effect_allele_frequency"]:
            d[c]=pd.to_numeric(d[c], errors="coerce")
        return d
    d = get("16:30983002-31983002")
    i=d["p_value"].idxmin(); r=d.loc[i]
    print(f"\n=== {acc} (multi-ancestry HFrEF meta) SLC5A2 TSS+/-500kb: n={len(d)} variants ===")
    print(f"   min p = {r['p_value']:.4g} at chr16:{int(r['base_pair_location']):,} {r.get('rsid','')} EAF={r['effect_allele_frequency']:.3f}")
    print(f"   n p<1e-5: {int((d['p_value']<1e-5).sum())} | p<5e-8: {int((d['p_value']<5e-8).sum())} | p<0.05: {int((d['p_value']<0.05).sum())} (expected {0.05*len(d):.0f})")
    gene = d[(d.base_pair_location>=31483002)&(d.base_pair_location<=31490860)]
    print(f"   gene body: n={len(gene)} min p={gene['p_value'].min() if len(gene) else float('nan'):.4g}")
    out[acc]=dict(n=len(d), min_p=float(d["p_value"].min()), pos=int(r["base_pair_location"]), rsid=str(r.get("rsid","")),
                  n_p1e5=int((d["p_value"]<1e-5).sum()), n_p5e8=int((d["p_value"]<5e-8).sum()))
    if acc=="GCST90475983":
        # more random windows, with sleeps and retries
        rng=np.random.default_rng(7)
        chrom_sizes={1:248956422,2:242193529,3:198295559,4:190214555,5:181538259,6:170805979,7:159345973,8:145138636,9:138394717,10:133797422,
                     11:135086622,12:133275309,13:114364328,14:107043718,15:101991189,16:90338345,17:83257441,18:80373285,19:58617616,20:64444167,21:46709983,22:50818468}
        wins=[]
        for k in range(24):
            c=int(rng.integers(1,23)); start=int(rng.integers(1,chrom_sizes[c]-1000000))
            for attempt in range(3):
                try:
                    dd=get(f"{c}:{start}-{start+1000000}")
                    if len(dd)>200:
                        wins.append(dict(chrom=c,start=start,n=len(dd),min_p=float(dd["p_value"].min())))
                    break
                except Exception as e:
                    time.sleep(4)
            time.sleep(2)
        mw=pd.DataFrame(wins)
        print(f"   random 1Mb windows: {len(mw)}; median n={mw['n'].median():.0f}; median min_p={mw['min_p'].median():.3g}; "
              f"fraction with min_p <= SLC5A2 min_p ({d['p_value'].min():.3g}): {(mw['min_p']<=d['p_value'].min()).mean():.3f}")
        out[acc]["random_windows"]=wins
json.dump(out, open("/app/analysis/out/gwas_hfref_windows.json","w"), indent=1)
