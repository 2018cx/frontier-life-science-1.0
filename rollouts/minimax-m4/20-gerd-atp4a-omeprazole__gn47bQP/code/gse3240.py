"""GSE3240: paired two-colour arrays, 8 GERD patients, gastric corpus biopsy
before vs after 90 days of omeprazole 40 mg/day.  Cy5 = after, Cy3 = before."""
import gzip, numpy as np, pandas as pd
from scipy import stats

lines = gzip.open("geo/GSE3240_series_matrix.txt.gz","rt", errors="replace").read().split("\n")
i = [k for k,l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
hdr = [x.strip('"') for x in lines[i+1].split("\t")]
data = [l.split("\t") for l in lines[i+2:] if l.strip() and not l.startswith("!series_matrix_table_end")]
df = pd.DataFrame(data, columns=hdr)
df["ID_REF"] = df["ID_REF"].astype(int)
for c in hdr[1:]:
    df[c] = pd.to_numeric(df[c], errors="coerce")
print("spots:", len(df), "samples:", hdr[1:])
print("non-missing per sample:", [int(df[c].notna().sum()) for c in hdr[1:]])

# platform annotation
txt = open("geo/GPL2799.soft.txt").read().split("\n")
j = [k for k,l in enumerate(txt) if l.startswith("!platform_table_begin")][0]
cols = txt[j+1].rstrip("\r").split("\t")
ann = pd.DataFrame([l.rstrip("\r").split("\t") for l in txt[j+2:] if l.strip() and not l.startswith("!platform_table_end")],
                   columns=cols)
ann["ID"] = ann["ID"].astype(int)
ann["Gene symbol"] = ann["Gene symbol"].str.strip().str.upper()
ann = ann[ann["Gene symbol"].notna() & (ann["Gene symbol"]!="") & (ann["Gene symbol"]!="NA")]
print("annotated spots:", len(ann), "unique symbols:", ann["Gene symbol"].nunique())

m = df.merge(ann[["ID","Gene symbol","CLONE_ID"]], left_on="ID_REF", right_on="ID", how="inner")
samples = hdr[1:]
m["mean_lr"] = m[samples].mean(axis=1)
m["n"] = m[samples].notna().sum(axis=1)
print("merged spots:", len(m), "| spots with >=3 patients:", (m["n"]>=3).sum())
# gene-level: average duplicate spots per gene per patient, require >=4 patients
g = m[m["n"]>=3].groupby("Gene symbol")[samples].mean()
g = g[g.notna().sum(axis=1) >= 4]
print("genes analysed:", len(g))
res = []
for gene, row in g.iterrows():
    v = row.dropna().values
    t, p = stats.ttest_1samp(v, 0)
    res.append(dict(gene=gene, n=len(v), mean_log2ratio=float(np.mean(v)), sd=float(np.std(v, ddof=1)),
                    t=float(t), p=float(p)))
r = pd.DataFrame(res).sort_values("p")
from statsmodels.stats.multitest import multipletests
r["fdr"] = multipletests(r["p"], method="fdr_bh")[1]
print(r.head(25).to_string(index=False))
r.to_csv("gse3240_omeprazole_paired_DE.tsv", sep="\t", index=False)
print("\n== acid-related genes on this array ==")
for gene in ["ATP4A","ATP4B","CA2","CHGB","CHGA","SST","GHRL","MUC1","ATP1A1","ATP1B1","KCNQ1","KCNE2","HRH2","CCKBR","CHRM3","GAST","PGC","GIF","TFF1","TFF2","SLC26A9","AQP4","PDIA3","HSP90AA1"]:
    sub = r[r["gene"]==gene]
    if len(sub): print(f"  {gene:8s} n={sub.iloc[0]['n']} mean_log2ratio={sub.iloc[0]['mean_log2ratio']:+.3f} p={sub.iloc[0]['p']:.3g} fdr={sub.iloc[0]['fdr']:.3g}")
    else: print(f"  {gene:8s} not on array / insufficient data")
