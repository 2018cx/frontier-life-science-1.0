import gzip,pandas as pd
with gzip.open("analysis/data/Artery_Aorta.v8.egenes.txt.gz","rt") as f:d=pd.read_csv(f,sep="\t")
print(d[d.gene_name=="CACNA1C"].to_string(index=False))
with gzip.open("analysis/data/Artery_Aorta.v8.signif_variant_gene_pairs.txt.gz","rt") as f:
 print(f.readline().strip()); n=0;hits=[]
 for l in f:
  if l.startswith("ENSG00000151067.21"):
   n+=1
   if l.split("\t")[0]=="chr12_2410250_C_T_b38":hits.append(l)
 print("nominal-significant SNP-gene pairs =",n,"exact lead pairs =",len(hits),hits)
 print("No eGene-FDR significant pair is supplied in this member; beta-adjusted p remains genewise signal.")
