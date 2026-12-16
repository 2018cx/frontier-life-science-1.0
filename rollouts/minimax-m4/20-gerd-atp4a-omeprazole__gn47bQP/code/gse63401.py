"""GSE63401: rat surgical reflux oesophagitis, oesophageal tissue, 5 groups x 4.
Group1 sham | Group2 untreated esophagitis | Group3 STW5 2 ml/kg | Group4 STW5 0.5 ml/kg | Group5 omeprazole 30 mg/kg."""
import gzip, numpy as np, pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

lines = gzip.open("geo/GSE63401_series_matrix.txt.gz","rt", errors="replace").read().split("\n")
i = [k for k,l in enumerate(lines) if l.startswith("!series_matrix_table_begin")][0]
hdr = [x.strip('"') for x in lines[i+1].split("\t")]
data = [l.split("\t") for l in lines[i+2:] if l.strip() and not l.startswith("!series_matrix_table_end")]
df = pd.DataFrame(data, columns=hdr); df["ID_REF"] = df["ID_REF"].astype(int)
for c in hdr[1:]: df[c] = pd.to_numeric(df[c], errors="coerce")
groups = {}
for c,t in zip(hdr[1:], [l for l in lines if l.startswith("!Sample_title")][0].split("\t")[1:]):
    t = t.strip('"')
    key = ("sham" if "sham" in t else "untreated" if "untreated" in t else
           "STW5_2" if "STW5 2" in t else "STW5_0.5" if "STW5 0.5" in t else "omeprazole")
    groups.setdefault(key, []).append(c)
print({k:len(v) for k,v in groups.items()})

# annotation
txt = open("geo/GPL14797.soft.txt").read().split("\n")
j = [k for k,l in enumerate(txt) if l.startswith("!platform_table_begin")][0]
cols = txt[j+1].rstrip("\r").split("\t")
rows = [l.rstrip("\r").split("\t") for l in txt[j+2:] if l.strip() and not l.startswith("!platform_table_end")]
ann = pd.DataFrame(rows, columns=cols)
ann["ID"] = ann["ID"].astype(int)
ann = ann[ann["CONTROL_TYPE"]=="FALSE"]
ann = ann[ann["GENE_SYMBOL"].notna() & (ann["GENE_SYMBOL"]!="") & (ann["GENE_SYMBOL"]!="NA")]
ann["GENE_SYMBOL"] = ann["GENE_SYMBOL"].str.upper()
print("annotated probes:", len(ann), "genes:", ann["GENE_SYMBOL"].nunique())

m = df.merge(ann[["ID","GENE_SYMBOL","ENSEMBL_ID"]], left_on="ID_REF", right_on="ID", how="inner")
samples = hdr[1:]
m[samples] = np.log2(m[samples].to_numpy(dtype=float))
g = m.groupby("GENE_SYMBOL")[samples].mean()
print("genes:", len(g))

def contrast(a, b, name):
    va, vb = g[groups[a]].to_numpy(), g[groups[b]].to_numpy()
    lfc = va.mean(1) - vb.mean(1)
    t, p = stats.ttest_ind(va, vb, axis=1, equal_var=False)
    out = pd.DataFrame({"gene": g.index, "log2FC": lfc, "t": t, "p": p}).dropna()
    out["fdr"] = multipletests(out["p"], method="fdr_bh")[1]
    out = out.sort_values("p")
    print(f"\n### {name}: {a} vs {b}: n_genes={len(out)}  FDR<0.05: {(out['fdr']<0.05).sum()}  FDR<0.01: {(out['fdr']<0.01).sum()}")
    print(out.head(12).to_string(index=False))
    return out

dz = contrast("untreated", "sham", "DISEASE (esophagitis vs sham)")
om = contrast("omeprazole", "untreated", "DRUG (omeprazole vs untreated)")
s5 = contrast("STW5_2", "untreated", "COMPARATOR (STW5 2ml/kg vs untreated)")
om_sh = contrast("omeprazole", "sham", "omeprazole vs sham")

# reversal analysis
mg = dz.merge(om, on="gene", suffixes=("_dz","_om")).merge(s5, on="gene")
mg = mg.rename(columns={"log2FC":"log2FC_stw5","t":"t_stw5","p":"p_stw5","fdr":"fdr_stw5"})
sig = mg[mg["p_dz"]<0.01]
print("\n### reversal analysis")
print("all genes: Pearson r(disease log2FC, omeprazole log2FC) = %.3f (p=%.3g)" % stats.pearsonr(mg["log2FC_dz"], mg["log2FC_om"]))
print("disease p<0.01 genes n=%d: Pearson r = %.3f (p=%.3g) ; Spearman rho = %.3f" % (len(sig), *stats.pearsonr(sig["log2FC_dz"], sig["log2FC_om"]), stats.spearmanr(sig["log2FC_dz"], sig["log2FC_om"])[0]))
print("all genes Spearman rho(disease, omeprazole) = %.3f" % stats.spearmanr(mg["log2FC_dz"], mg["log2FC_om"])[0])
print("STW5 comparator (all genes): r = %.3f (p=%.3g)" % stats.pearsonr(mg["log2FC_dz"], mg["log2FC_stw5"]))
up = sig[sig["log2FC_dz"]>0]; dn = sig[sig["log2FC_dz"]<0]
print("disease-up genes (n=%d): median omeprazole log2FC = %+.3f ; median STW5 log2FC = %+.3f" % (len(up), up["log2FC_om"].median(), up["log2FC_stw5"].median()))
print("disease-down genes (n=%d): median omeprazole log2FC = %+.3f ; median STW5 log2FC = %+.3f" % (len(dn), dn["log2FC_om"].median(), dn["log2FC_stw5"].median()))
# permutation test on the reversal score
rng = np.random.default_rng(0)
score = up["log2FC_om"].mean() - dn["log2FC_om"].mean()
allv = mg["log2FC_om"].to_numpy(); nup, ndn = len(up), len(dn)
perm = np.array([rng.permutation(allv)[:nup].mean() - rng.permutation(allv)[:ndn].mean() for _ in range(20000)])
print("reversal score (mean omeprazole log2FC in disease-up minus disease-down) = %+.3f ; permutation p = %.3g" % (score, (np.sum(perm<=score)+1)/(len(perm)+1)))
# same score for STW5
score5 = up["log2FC_stw5"].mean() - dn["log2FC_stw5"].mean()
allv5 = mg["log2FC_stw5"].to_numpy()
perm5 = np.array([rng.permutation(allv5)[:nup].mean() - rng.permutation(allv5)[:ndn].mean() for _ in range(20000)])
print("STW5 reversal score = %+.3f ; permutation p = %.3g" % (score5, (np.sum(perm5<=score5)+1)/(len(perm5)+1)))
# fraction of disease-significant genes reversed
rev = ((sig["log2FC_dz"]*sig["log2FC_om"]) < 0).mean()
print("fraction of disease p<0.01 genes moving in the opposite direction under omeprazole: %.3f" % rev)
mg.to_csv("gse63401_contrasts.tsv", sep="\t", index=False)
# inflammatory genes
print("\n### selected genes (log2FC disease | omeprazole vs untreated | STW5 vs untreated)")
for gene in ["IL1B","IL6","TNF","CXCL1","CXCL2","CCL2","MMP3","MMP9","PTGS2","NOS2","S100A8","REG1A","CLDN1","CLDN4","KRT20","ATP4A","ATP4B","GAST","CHGA"]:
    s = mg[mg["gene"]==gene]
    if len(s): print(f"  {gene:8s} {s.iloc[0]['log2FC_dz']:+.2f} (fdr {s.iloc[0]['fdr_dz']:.2g}) | {s.iloc[0]['log2FC_om']:+.2f} (fdr {s.iloc[0]['fdr_om']:.2g}) | {s.iloc[0]['log2FC_stw5']:+.2f}")
