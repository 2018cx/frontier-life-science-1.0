import pysam, pandas as pd, time, json
GENE="ENSG00000077238"; W=(26300000,28400000)
base="https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
datasets={
 "gtexv10_blood":("QTS000015/QTD000356/QTD000356.all.tsv.gz","eqtl/gtex_blood.tbi"),
 "onek1k_monocyte":("QTS000038/QTD000609/QTD000609.all.tsv.gz","eqtl/onek1k_mono.tbi"),
 "onek1k_cd4t":("QTS000038/QTD000612/QTD000612.all.tsv.gz","eqtl/onek1k_cd4t.tbi"),
 "sun2018_pqtl":("QTS000035/QTD000584/QTD000584.all.tsv.gz","eqtl/sun_pqtl.tbi"),
}
def robust_fetch(path, idx, tries=8):
    last=None
    for t in range(tries):
        try:
            tb=pysam.TabixFile(base+"/"+path, index=idx)
            return [r.split("\t") for r in tb.fetch("16", W[0], W[1])]
        except Exception as e:
            last=e; time.sleep(2+t)
    raise last
summary={}
for name,(path,idx) in datasets.items():
    try:
        rows=robust_fetch(path,idx)
    except Exception as e:
        print(name,"FAILED:",e); continue
    df=pd.DataFrame(rows)
    hdr=rows[0]
    print("\n==",name,"window rows:",len(df),"cols:",df.shape[1])
    if df.shape[1]==19:
        df.columns=["molecular_trait_id","chromosome","position","ref","alt","variant","ma_samples","maf","pvalue","beta","se","type","ac","an","r2","object_id","gene_id","median_tpm","rsid"]
        sub=df[df.gene_id==GENE].copy()
        sub["pvalue"]=pd.to_numeric(sub.pvalue, errors="coerce")
        print(f"  IL4R rows={len(sub)} min p={sub.pvalue.min():.3e} n<5e-8={(sub.pvalue<5e-8).sum()} median_tpm={sub.median_tpm.iloc[0] if len(sub) else 'NA'}")
        if len(sub): sub.to_csv(f"eqtl/IL4R_{name}.tsv", sep="\t", index=False)
        summary[name]={"rows":len(sub),"minp":float(sub.pvalue.min()) if len(sub) else None}
    else:
        print("  nonstandard schema; first row:", rows[0][:12])
        traits=df[0].unique()
        print("  n traits in window:", len(traits), "examples:", traits[:6])
        summary[name]={"schema":"nonstandard","ntraits":len(traits)}
json.dump(summary, open("eqtl/screen_round2.json","w"), indent=1)
