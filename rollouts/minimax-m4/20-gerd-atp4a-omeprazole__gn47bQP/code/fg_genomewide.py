"""Genome-wide pass over FinnGen R10 GERD (K11_REFLUX) summary statistics."""
import sys, json, numpy as np, pandas as pd; sys.path.insert(0,"/app/analysis")
import pysam
from scipy import stats

path = "fg/finngen_R10_K11_REFLUX.gz"
tbx = pysam.TabixFile(path)
print("contigs:", tbx.contigs)
# 1) genome-wide significant variants
hits=[]
n=0
for row in tbx.fetch():
    n += 1
    f = row.split("\t")
    p = float(f[6])
    if p < 5e-8:
        hits.append((f[0], int(f[1]), f[2], f[3], f[4], f[5], p, float(f[8]), float(f[9]), float(f[10]),
                     float(f[11]), float(f[12])))
print("total variants in file:", n)
print("variants with p<5e-8:", len(hits))
h = pd.DataFrame(hits, columns=["chrom","pos","ref","alt","rsid","nearest","p","beta","se","af","af_cases","af_controls"])
h = h.sort_values(["chrom","pos"])
# cluster into loci (merge within 1 Mb)
loci=[]
cur=[h.iloc[0]]
for i in range(1,len(h)):
    r = h.iloc[i]
    if r["chrom"]==cur[-1]["chrom"] and r["pos"]-cur[-1]["pos"] < 1_000_000:
        cur.append(r)
    else:
        loci.append(cur); cur=[r]
loci.append(cur)
rows=[]
for L in loci:
    L = pd.DataFrame(L)
    b = L.loc[L["p"].idxmin()]
    rows.append(dict(chrom=b["chrom"], pos=int(b["pos"]), rsid=b["rsid"], nearest=b["nearest"], p=b["p"],
                     beta=b["beta"], se=b["se"], af=b["af"], nvar=len(L)))
loci_df = pd.DataFrame(rows).sort_values("p")
print("\n### GERD genome-wide significant loci:", len(loci_df))
print(loci_df.head(40).to_string(index=False))
loci_df.to_csv("fg/gerd_gw_loci.tsv", sep="\t", index=False)
genes = set()
for s in loci_df["nearest"]:
    for g in str(s).split(","):
        genes.add(g.strip())
print("\nacid-pathway genes among the GWAS loci:",
      sorted(genes & {"ATP4A","ATP4B","HRH2","CCKBR","CHRM3","GAST","KCNQ1","KCNE2","CA2","SLC4A2","SLC26A9","MUC1","PGC","GIF","CHGA","SST","GHRL","AQP4","GPR68","ATP1A1","ATP1B1"}))
