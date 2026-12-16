"""Mock-controlled SARS-CoV-2 infection of human lung cells (GSE147507 raw read counts).
DE with PyDESeq2 per cell system; module scores with a competitive randomisation test."""
import sys, warnings
import numpy as np, pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from common import GENE_SETS, cpm_log, competitive_test
warnings.filterwarnings("ignore")

RAW = "/app/data/raw/geo/GSE147507_RawReadCounts_Human.tsv.gz"
TAB = "/app/analysis/tables/"

df = pd.read_csv(RAW, sep="\t", index_col=0)
df.index.name = "gene"
df = df[~df.index.duplicated()]
print("genes", df.shape[0], "samples", df.shape[1])

def pick(prefix_test, prefix_ref):
    return [c for c in df.columns if c.startswith(prefix_test)], [c for c in df.columns if c.startswith(prefix_ref)]

CONTRASTS = {
    "NHBE_SARSvsMock":   pick("Series1_NHBE_SARS-CoV-2", "Series1_NHBE_Mock"),
    "Calu3_SARSvsMock":  pick("Series7_Calu3_SARS-CoV-2", "Series7_Calu3_Mock"),
    "A549ACE2_SARSvsMock": pick("Series6_A549-ACE2_SARS-CoV-2", "Series6_A549-ACE2_Mock"),
    "A549_SARSvsMock":   pick("Series5_A549_SARS-CoV-2", "Series5_A549_Mock"),
    "NHBE_IAVvsMock":    pick("Series9_NHBE_IAV_", "Series9_NHBE_Mock"),
    "NHBE_IFNB12hvsMock": pick("Series9_NHBE_IFNB_12h", "Series9_NHBE_Mock"),
}

de_all, scores = {}, []
for name, (test, ref) in CONTRASTS.items():
    cols = ref + test
    sub = df[cols]
    keep = (sub >= 10).sum(axis=1) >= min(3, len(cols) / 2)
    sub = sub[keep]
    meta = pd.DataFrame({"condition": ["ref"] * len(ref) + ["test"] * len(test)}, index=cols)
    dds = DeseqDataSet(counts=sub.T.astype(int), metadata=meta, design="~condition",
                       refit_cooks=False, quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["condition", "test", "ref"], quiet=True)
    st.summary()
    res = st.results_df.copy()
    res.to_csv(TAB + f"DE_GSE147507_{name}.tsv", sep="\t")
    de_all[name] = res
    print(f"{name}: test={len(test)} ref={len(ref)} genes tested={len(res)} "
          f"padj<0.05={int((res.padj < 0.05).sum())} "
          f"up={int(((res.padj < 0.05) & (res.log2FoldChange > 0)).sum())} "
          f"down={int(((res.padj < 0.05) & (res.log2FoldChange < 0)).sum())}")

# ---- module scores (log2 CPM) with competitive test
lcpm = cpm_log(df.astype(float))
for name, (test, ref) in CONTRASTS.items():
    cols = ref + test
    e = lcpm[cols]
    grp = np.array([False] * len(ref) + [True] * len(test))
    for gs, genes in GENE_SETS.items():
        r = competitive_test(e, genes, grp)
        r.update(contrast=name, gene_set=gs)
        scores.append(r)
    # IFN-beta has n=2 per group; descriptive module scores only
scores = pd.DataFrame(scores)
scores.to_csv(TAB + "modules_GSE147507.csv", index=False)
print(scores.pivot(index="gene_set", columns="contrast", values="cohens_d").round(2).to_string())
print(scores.pivot(index="gene_set", columns="contrast", values="p_perm").round(4).to_string())

# ---- per-gene table for key genes across contrasts
key = ["PARP1", "PARP2", "HPF1", "PARG", "XRCC1", "AIFM1", "MIF", "RIPK1", "RIPK3", "MLKL",
       "NLRP3", "CASP1", "GSDMD", "IL1B", "DDX58", "IFIH1", "IFNB1", "ISG15", "MX1", "IL6", "TNF",
       "CXCL8", "CXCL10", "GAPDH", "ACTB"]
rows = []
for g in key:
    for name, res in de_all.items():
        if g in res.index:
            r = res.loc[g]
            rows.append(dict(gene=g, contrast=name, baseMean=r.baseMean, log2FC=r.log2FoldChange,
                             pvalue=r.pvalue, padj=r.padj))
pd.DataFrame(rows).to_csv(TAB + "keygenes_GSE147507.csv", index=False)
kg = pd.DataFrame(rows)
print(kg.pivot(index="gene", columns="contrast", values="log2FC").round(2).to_string())
print(kg.pivot(index="gene", columns="contrast", values="padj").round(3).to_string())
