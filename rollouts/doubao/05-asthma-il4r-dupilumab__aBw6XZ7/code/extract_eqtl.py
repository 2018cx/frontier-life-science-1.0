import pysam, pandas as pd
GENE="ENSG00000077238"
W=(26300000,28400000)
datasets={
 "gtexv10_lung":("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/QTD000271/QTD000271.all.tsv.gz","eqtl/QTD000271.gtex_lung.tbi"),
 "onek1k_bcell":("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000038/QTD000606/QTD000606.all.tsv.gz","eqtl/QTD000606.onek1k_bcell.tbi"),
 "eqtlgen_blood":("https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000001/QTD000001/QTD000001.all.tsv.gz","eqtl/QTD000001.eqtlgen.tbi"),
}
cols=["molecular_trait_id","chromosome","position","ref","alt","variant","ma_samples","maf","pvalue","beta","se","type","ac","an","r2","object_id","gene_id","median_tpm","rsid"]
for name,(url,idx) in datasets.items():
    tb=pysam.TabixFile(url, index=idx)
    rows=[r.split("\t") for r in tb.fetch("16", W[0], W[1])]
    df=pd.DataFrame(rows, columns=cols)
    sub=df[df.gene_id==GENE].copy()
    for c in ["position","pvalue","beta","se","maf"]:
        sub[c]=pd.to_numeric(sub[c], errors="coerce")
    sub.to_csv(f"eqtl/IL4R_{name}.tsv", sep="\t", index=False)
    print(name, "window rows:", len(df), "| IL4R rows:", len(sub),
          "| min p:", sub.pvalue.min(), "| n p<5e-8:", (sub.pvalue<5e-8).sum(),
          "| n SNP:", (sub.type=='SNP').sum())
