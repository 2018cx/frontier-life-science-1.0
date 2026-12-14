import pandas as pd, numpy as np
fg=pd.read_csv("/app/analysis/finngen/hypertenc_chr12_region.tsv",sep="\t")
fg.columns=["chrom","pos","ref","alt","rsids","nearest_genes","pval","mlogp","beta","sebeta",
            "af_alt","af_alt_cases","af_alt_controls"]
print("variants in 1.72-2.95Mb:",len(fg))
lead=fg.loc[fg.pval.idxmin()]
print("\nlead variant:")
print(lead.to_string())
sig=(fg.pval<5e-8).sum()
print("\nvariants p<5e-8:",sig)
print(fg[fg.pval<5e-8].sort_values("pval")[["pos","ref","alt","rsids","nearest_genes","pval","beta","sebeta"]].head(15).to_string(index=False))
# GTEx independent eQTL lead variants
gtex_leads={"Artery_Tibial_1":(2075394,"C","T"),"Artery_Tibial_2":(2026321,"C","T"),
            "Artery_Aorta_1":(2329644,"G","A"),"Heart_Atrial_1":(2651921,"G","A")}
print("\nFinnGen stats at GTEx eQTL lead variants (exact pos+alleles):")
for name,(pos,ref,alt) in gtex_leads.items():
    m=fg[(fg.pos==pos)&(fg.ref==ref)&(fg.alt==alt)]
    if len(m): r=m.iloc[0]; print(f"{name:18s} {pos} {ref}>{alt}: p={r.pval:.3g} beta={r.beta:.4f} se={r.sebeta:.4f} rsid={r.rsids} gene={r.nearest_genes}")
    else:
        m2=fg[fg.pos==pos]; print(f"{name:18s} {pos}: no exact allele match; rows at pos={len(m2)}")
# where is the signal peak relative to CACNA1C body (1,970,772-2,697,950)
print("\nmin-p position inside CACNA1C body (1970772-2697950)?", 1970772<=lead.pos<=2697950)
# distribution
fg["ml10"]=-np.log10(fg.pval)
fg.to_csv("/app/analysis/finngen/hypertenc_chr12_region_clean.tsv",sep="\t",index=False)
print("\nquantiles of -log10p:", fg.ml10.quantile([.5,.9,.99]).round(2).tolist(), "max",round(fg.ml10.max(),2))
