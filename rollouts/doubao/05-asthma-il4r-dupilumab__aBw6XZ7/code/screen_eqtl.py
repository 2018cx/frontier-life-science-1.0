import pysam, pandas as pd
GENE="ENSG00000077238"; W=(26300000,28400000)
base="https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats"
datasets={
 "gtexv10_blood":("QTS000015/QTD000356/QTD000356.all.tsv.gz","eqtl/gtex_blood.tbi"),
 "onek1k_monocyte":("QTS000038/QTD000609/QTD000609.all.tsv.gz","eqtl/onek1k_mono.tbi"),
 "onek1k_cd4t":("QTS000038/QTD000612/QTD000612.all.tsv.gz","eqtl/onek1k_cd4t.tbi"),
 "sun2018_pqtl":("QTS000035/QTD000584/QTD000584.all.tsv.gz","eqtl/sun_pqtl.tbi"),
}
for name,(path,idx) in datasets.items():
    tb=pysam.TabixFile(base+"/"+path, index=idx)
    rows=[r.split("\t") for r in tb.fetch("16", W[0], W[1])]
    df=pd.DataFrame(rows)
    print("\n==",name,"cols:",len(df.columns),"window rows:",len(df))
    print("header-like first row:", df.iloc[0].tolist()[:11])
    # find gene column
    hdr_guess=rows[0]
    gene_cols=[i for i,v in enumerate(hdr_guess) if v in ("gene_id","molecular_trait_id")]
    for gc in gene_cols:
        sub=df[df[gc]==GENE]
        if len(sub):
            pcol=hdr_guess.index("pvalue")
            pv=pd.to_numeric(sub[pcol], errors="coerce")
            print(f"  via col {gc} ({hdr_guess[gc]}): IL4R rows={len(sub)} min p={pv.min():.3e} n<5e-8={(pv<5e-8).sum()}")
            break
    else:
        # aptamer dataset: list unique traits in window containing IL4R-ish
        if name=="sun2018_pqtl":
            print("  unique trait ids (first 10):", df[0].unique()[:10])
