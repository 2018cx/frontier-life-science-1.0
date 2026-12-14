import pandas as pd, numpy as np, json
de = pd.read_csv("/app/analysis/results/geod44856_de.tsv", sep="\t")
de = de.drop(columns=[c for c in ("gene","ensg") if c in de.columns])
de["entrez"] = de.probe.str.replace("_at", "", regex=False).astype(int)
em = pd.read_csv("/app/analysis/data/biomart_entrez_map.tsv", sep="\t")
em.columns = ["entrez", "gene", "ensg"]
em = em.dropna(subset=["entrez"]).drop_duplicates("entrez")
em["entrez"] = em.entrez.astype(int)
de = de.merge(em, on="entrez", how="left")
de.to_csv("/app/analysis/results/geod44856_de_annotated.tsv", sep="\t", index=False)
print("annotated:", de.gene.notna().sum(), "of", len(de))
print("\nTTR (entrez 7276):")
print(de[de.entrez == 7276][["probe","log2FC_V30M_minus_WT","p","fdr_bh","gene"]].to_string(index=False))
focus = ["HSPA5","DDIT3","ATF4","HSPA1A","HSPB1","HSP90B1","PDIA4","XBP1","ATF3","ATF6",
         "ICAM1","VCAM1","SELP","IL6","TNF","B2M","RBP4","APOE","CLU","SERPINA1","ALB","TTR"]
sub = de[de.gene.isin(focus)].sort_values("p")
print("\nFocus genes:")
print(sub[["gene","log2FC_V30M_minus_WT","p","fdr_bh"]].to_string(index=False))
# global nominal-signal enrichment
p = de.p.dropna().values
from scipy.stats import kstest
ks = kstest(p, "uniform")
print("\nKS test p-values vs uniform: D=%.3f p=%.2e" % ks)
print("counts p<0.05:", (p<0.05).sum(), " expected:", int(len(p)*0.05),
      "| p<0.01:", (p<0.01).sum(), " expected:", int(len(p)*0.01))
# direction among p<0.01
s = de[de.p<0.01]
print("nominal p<0.01 up/down:", (s.log2FC_V30M_minus_WT>0).sum(), (s.log2FC_V30M_minus_WT<0).sum())
print("\nTop 12 annotated nominal hits:")
print(de.dropna(subset=["gene"]).sort_values("p").head(12)[["gene","log2FC_V30M_minus_WT","p","fdr_bh"]].to_string(index=False))
