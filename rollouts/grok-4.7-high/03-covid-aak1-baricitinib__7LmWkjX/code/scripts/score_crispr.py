#!/usr/bin/env python3
"""Score AAK1 and control genes from raw CRISPR sgRNA counts.

Method
------
For each screen and contrast (selected vs control):
1. Add a pseudocount of 1.
2. Convert columns to counts-per-million (CPM).
3. For each sgRNA, log2 fold change = log2(mean CPM_selected) - log2(mean CPM_control).
   Negative LFC means the guide is depleted in the virus-selected (resistant) population,
   the expected direction for a proviral host factor in a survival/resistance screen.
4. Gene score = median LFC across its sgRNAs.
5. Empirical rank and two-sided percentile among all genes with >=3 sgRNAs.
6. Also report a simple guide-consistency statistic: fraction of guides with LFC < 0,
   and a one-sample Wilcoxon signed-rank p-value of guide LFCs vs 0 (small n, descriptive).

Controls: ACE2, CTSL, and other entry factors are positive controls where the cell model
expresses them. Non-targeting or known non-hits serve as null. JAK1/JAK2 and BMP2K are
specificity comparators for the drug side, not expected host factors a priori.
"""
import gzip
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

FOCUS = [
    "AAK1", "GAK", "BMP2K", "JAK1", "JAK2", "TYK2",
    "ACE2", "TMPRSS2", "CTSL", "CTSB", "FURIN",
    "AP2M1", "AP2A1", "AP2A2", "AP2B1", "AP2S1",
    "CLTC", "RAB7A", "ATP6V1A", "NPC1", "PIK3C3",
    "AP1G1", "AP1B1", "ATP8B1", "DYNC1H1", "CCZ1", "CCZ1B",
    "VPS16", "VPS33A", "VPS39", "VPS41", "TMEM106B",
    "SCARB1", "AXL", "NRP1", "TPCN2",
]


def cpm(df_counts):
    totals = df_counts.sum(axis=0)
    return df_counts.div(totals, axis=1) * 1e6


def gene_lfc(df, gene_col, sel_cols, ctrl_cols, min_guides=3):
    counts = df[sel_cols + ctrl_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    # drop guides with near-zero counts in both conditions (library absences)
    keep = counts.sum(axis=1) >= 10
    sub = df.loc[keep].copy()
    counts = counts.loc[keep]
    mat = cpm(counts) + 1.0  # pseudocount in CPM space
    lfc = np.log2(mat[sel_cols].mean(axis=1)) - np.log2(mat[ctrl_cols].mean(axis=1))
    sub = sub.assign(lfc=lfc.values)
    rows = []
    for gene, g in sub.groupby(sub[gene_col].astype(str).str.upper()):
        vals = g["lfc"].to_numpy()
        if len(vals) < min_guides and gene not in FOCUS:
            # still keep focus genes even if fewer guides
            if gene not in FOCUS:
                continue
        if len(vals) < 2:
            continue
        med = float(np.median(vals))
        # Wilcoxon requires non-zero differences; skip if all zero
        if np.allclose(vals, 0):
            p = 1.0
        else:
            try:
                p = float(stats.wilcoxon(vals, alternative="two-sided").pvalue)
            except ValueError:
                p = np.nan
        rows.append({
            "gene": gene,
            "n_guides": int(len(vals)),
            "median_lfc": med,
            "mean_lfc": float(np.mean(vals)),
            "frac_neg": float(np.mean(vals < 0)),
            "wilcoxon_p": p,
        })
    res = pd.DataFrame(rows)
    # rank by median_lfc ascending (more depleted = smaller rank)
    res = res.sort_values("median_lfc")
    res["rank_depleted"] = np.arange(1, len(res) + 1)
    res["percentile_depleted"] = res["rank_depleted"] / len(res)
    # also enrichment rank
    res["rank_enriched"] = res["rank_depleted"].max() + 1 - res["rank_depleted"]
    return res, sub


def summarize_focus(res, label):
    f = res[res["gene"].isin(FOCUS)].copy()
    f.insert(0, "screen", label)
    return f.sort_values("median_lfc")


# ---------- GSE197962: Calu-3-like? survival screens vs variants ----------
# From header: WT, Alpha, Beta selected populations vs Uninfected. Input is library.
df = pd.read_csv("/app/analysis/data/screens/raw/GSE197962_sgRNA_counts.txt.gz", sep="\t")
contrasts_197 = {
    "GSE197962_WT_vs_Uninfected": (["WT"], ["Uninfected_1", "Uninfected_2"]),
    "GSE197962_Alpha_vs_Uninfected": (["Alpha_1", "Alpha_2"], ["Uninfected_1", "Uninfected_2"]),
    "GSE197962_Beta_vs_Uninfected": (["Beta_1", "Beta_2"], ["Uninfected_1", "Uninfected_2"]),
    "GSE197962_WT_vs_Input": (["WT"], ["Input_1", "Input_2"]),
}

focus_frames = []
guide_frames = []
for label, (sel, ctrl) in contrasts_197.items():
    res, guides = gene_lfc(df, "Gene", sel, ctrl)
    res.to_csv(OUT / f"{label}_gene_lfc.tsv", sep="\t", index=False)
    focus_frames.append(summarize_focus(res, label))
    g = guides[guides["Gene"].astype(str).str.upper().isin(FOCUS)].copy()
    g.insert(0, "screen", label)
    guide_frames.append(g[["screen", "sgRNA", "Gene", "lfc"]])
    # null distribution snapshot
    print(label, "genes", len(res),
          "AAK1", res.loc[res.gene=="AAK1", ["median_lfc","rank_depleted","percentile_depleted","n_guides","frac_neg","wilcoxon_p"]].to_dict("records"),
          "ACE2", res.loc[res.gene=="ACE2", ["median_lfc","rank_depleted","percentile_depleted","frac_neg"]].to_dict("records"),
          "CTSL", res.loc[res.gene=="CTSL", ["median_lfc","rank_depleted","percentile_depleted","frac_neg"]].to_dict("records"))

# ---------- GSE177543 HEK293-hACE2 Brunello KO, SARS-CoV-2 ----------
# Columns: BrCov-ST (strong selection?), BrCov-ND, controls D10/D15/T0
df3 = pd.read_csv("/app/analysis/data/screens/raw/GSE177543_hek_ko_2_reads.tsv.gz", sep="\t")
contrasts_177 = {
    "GSE177543_BrCovST_vs_D15Cont": (["BrCov-ST1","BrCov-ST2","BrCov-ST3"], ["D15-Cont1","D15-Cont2","D15-Cont3"]),
    "GSE177543_BrCovND_vs_D15Cont": (["BrCov-ND1","BrCov-ND2","BrCov-ND3"], ["D15-Cont1","D15-Cont2","D15-Cont3"]),
    "GSE177543_BrCovST_vs_T0": (["BrCov-ST1","BrCov-ST2","BrCov-ST3"], ["BrT0puro1","BrT0puro2","BrT0puro3"]),
}
for label, (sel, ctrl) in contrasts_177.items():
    res, guides = gene_lfc(df3, "Gene", sel, ctrl)
    res.to_csv(OUT / f"{label}_gene_lfc.tsv", sep="\t", index=False)
    focus_frames.append(summarize_focus(res, label))
    g = guides[guides["Gene"].astype(str).str.upper().isin(FOCUS)].copy()
    g.insert(0, "screen", label)
    guide_frames.append(g[["screen", "sgRNA", "Gene", "lfc"]])
    print(label, "genes", len(res),
          "AAK1", res.loc[res.gene=="AAK1", ["median_lfc","rank_depleted","percentile_depleted","n_guides","frac_neg","wilcoxon_p"]].to_dict("records"),
          "ACE2", res.loc[res.gene=="ACE2", ["median_lfc","rank_depleted","percentile_depleted","frac_neg"]].to_dict("records"))

focus = pd.concat(focus_frames, ignore_index=True)
focus.to_csv(OUT / "focus_genes_all_screens.tsv", sep="\t", index=False)
pd.concat(guide_frames, ignore_index=True).to_csv(OUT / "focus_guides_lfc.tsv", sep="\t", index=False)
print("wrote", OUT / "focus_genes_all_screens.tsv", "rows", len(focus))
