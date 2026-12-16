"""Auxiliary analysis of raw counts from GEO GSE315250.

This is a mouse BV2 microglial TDP-43-NLS perturbation, not human AD brain.
The interferon signature is specified before testing and includes downstream
response genes as well as the pathway's receptor/signalling components.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy.stats import ttest_ind

ROOT = Path("/app/analysis")
counts = pd.read_csv(ROOT / "GSE315250_total_count.txt.gz", sep="\t", index_col=0)
anno = pd.read_csv(
    ROOT / "GSE315250_fpkm.anno.txt.gz", sep="\t", usecols=["name", "GeneName"]
).dropna().drop_duplicates("name").set_index("name")["GeneName"]
counts = counts.loc[anno.index.intersection(counts.index)].copy()
counts.index = anno.loc[counts.index].astype(str)
counts = counts.groupby(level=0, sort=False).sum()
counts = counts.loc[counts.sum(axis=1) >= 10]

metadata = pd.DataFrame(
    {"condition": ["GFP"] * 3 + ["NLS"] * 3}, index=counts.columns
)
dds = DeseqDataSet(
    counts=counts.T,
    metadata=metadata,
    design="~condition",
    refit_cooks=True,
    quiet=True,
)
dds.deseq2()
res = DeseqStats(
    dds, contrast=["condition", "NLS", "GFP"], quiet=True
)
res.summary()
de = res.results_df.copy()
de.index.name = "gene"
de.sort_values("pvalue").to_csv(ROOT / "GSE315250_DESeq2_all_genes.csv")

# Canonical type-I-interferon response/signalling genes, fixed before looking at DE.
signature = [
    "Ifnar1", "Ifnar2", "Jak1", "Tyk2", "Stat1", "Stat2", "Irf7", "Irf9",
    "Isg15", "Mx1", "Mx2", "Oas1a", "Oas1b", "Oas1c", "Oas1d", "Oas1e",
    "Oas2", "Oas3", "Ifit1", "Ifit3", "Ifitm1", "Ifitm3", "Rsad2",
    "Usp18", "Ddx58", "Ifih1", "Bst2", "Xaf1", "Parp9", "Parp10",
    "Samd9l", "Herc5", "Herc6", "Trim25",
]
found = [g for g in signature if g in de.index]
sig_de = de.loc[found].copy()
sig_de.to_csv(ROOT / "GSE315250_interferon_signature_DESeq2.csv")

# A sample-level score gives a direct, reproducible effect-size summary.
norm = np.asarray(dds.layers["normed_counts"])
lognorm = pd.DataFrame(np.log2(norm + 1), index=counts.columns, columns=counts.index)
# Standardize each gene across the six samples, then average available genes.
z = lognorm[found].apply(lambda x: (x - x.mean()) / x.std(ddof=1), axis=0)
score = z.mean(axis=1)
test = ttest_ind(score.iloc[3:], score.iloc[:3], equal_var=False)
score.to_csv(ROOT / "GSE315250_interferon_scores.csv")

summary = {
    "dataset": "GSE315250",
    "design": "mouse BV2 microglia; TDP43-NLS versus GFP; three replicates per group",
    "genes_tested_after_filter": int(de.shape[0]),
    "signature_genes_tested": found,
    "signature_genes_not_found": [g for g in signature if g not in de.index],
    "genes_with_padj_lt_0.05": int((de.padj < 0.05).sum()),
    "signature_genes_with_padj_lt_0.05": [
        g for g in found if de.loc[g, "padj"] < 0.05
    ],
    "signature_genes_up_at_padj_lt_0.05": int(
        ((sig_de.padj < 0.05) & (sig_de.log2FoldChange > 0)).sum()
    ),
    "signature_genes_down_at_padj_lt_0.05": int(
        ((sig_de.padj < 0.05) & (sig_de.log2FoldChange < 0)).sum()
    ),
    "score_welch_t": float(test.statistic),
    "score_welch_df": float(test.df),
    "score_welch_p": float(test.pvalue),
    "mean_score_GFP": float(score.iloc[:3].mean()),
    "mean_score_NLS": float(score.iloc[3:].mean()),
    "caveat": "Auxiliary perturbation evidence only; not human AD or TDP-43-positive AD brain.",
}
(ROOT / "GSE315250_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
print(sig_de[["baseMean", "log2FoldChange", "pvalue", "padj"]].to_string())
