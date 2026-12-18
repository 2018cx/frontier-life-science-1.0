#!/usr/bin/env python3
"""Rescore screens with the survival-screen polarity made explicit.

In a knockout survival screen, guides against a proviral host factor are ENRICHED
in the virus-selected population relative to the uninfected or input population.
Positive control: ACE2 (and CTSL in Calu-3, which uses the endosomal route).

Gene score = median log2(CPM_selected+1) - log2(CPM_control+1).
Positive median LFC = enrichment = proviral direction.
Empirical one-sided p = (number of genes with median LFC >= this gene) / N,
restricted to genes with >=3 guides. This is a rank statistic, not a model-based FDR.
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

OUT = Path("/app/analysis/results")
FOCUS = ["AAK1","GAK","BMP2K","JAK1","JAK2","TYK2","ACE2","TMPRSS2","CTSL","CTSB",
         "AP2M1","AP2A1","AP2B1","AP2S1","CLTC","RAB7A","AP1G1","AP1B1","ATP8B1",
         "PIK3C3","NPC1","SCARB1","FURIN","ATP6V1A"]

def score(df, gene_col, sel, ctrl, label, min_total=20):
    counts = df[sel+ctrl].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    keep = counts.sum(axis=1) >= min_total
    sub = df.loc[keep, [gene_col]].copy()
    counts = counts.loc[keep]
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    lfc = np.log2(cpm[sel].mean(axis=1)+1) - np.log2(cpm[ctrl].mean(axis=1)+1)
    sub["lfc"] = lfc.to_numpy()
    sub["gene"] = sub[gene_col].astype(str).str.upper().str.replace(r"\s.*","", regex=True)
    # strip species prefixes if any
    rows=[]
    guide_rows=[]
    for gene, g in sub.groupby("gene"):
        vals=g["lfc"].to_numpy()
        if len(vals)<3 and gene not in FOCUS:
            continue
        if len(vals)<2:
            continue
        med=float(np.median(vals))
        try:
            p=float(stats.wilcoxon(vals, alternative="greater").pvalue)  # enrichment
        except ValueError:
            p=np.nan
        rows.append(dict(gene=gene, n_guides=int(len(vals)), median_lfc=med,
                         mean_lfc=float(np.mean(vals)), frac_pos=float(np.mean(vals>0)),
                         wilcoxon_greater_p=p))
    res=pd.DataFrame(rows).sort_values("median_lfc", ascending=False)
    res["rank_enriched"]=np.arange(1, len(res)+1)
    res["pct_enriched"]=res["rank_enriched"]/len(res)
    # empirical one-sided: fraction of genes at least as enriched
    res["emp_p_enriched"]=res["rank_enriched"]/len(res)
    res.insert(0,"screen",label)
    res.to_csv(OUT/f"{label}_enrich.tsv", sep="\t", index=False)
    return res

def show(res, genes):
    s=res[res.gene.isin(genes)][["screen","gene","n_guides","median_lfc","frac_pos","rank_enriched","pct_enriched","emp_p_enriched","wilcoxon_greater_p"]]
    return s.sort_values("median_lfc", ascending=False)

frames=[]

df=pd.read_csv("/app/analysis/data/screens/raw/GSE197962_sgRNA_counts.txt.gz", sep="\t")
contrasts={
 "GSE197962_Calu3_WT_vs_Uninf":(["WT"],["Uninfected_1","Uninfected_2"]),
 "GSE197962_Calu3_Alpha_vs_Uninf":(["Alpha_1","Alpha_2"],["Uninfected_1","Uninfected_2"]),
 "GSE197962_Calu3_Beta_vs_Uninf":(["Beta_1","Beta_2"],["Uninfected_1","Uninfected_2"]),
}
for lab,(sel,ctrl) in contrasts.items():
    frames.append(score(df,"Gene",sel,ctrl,lab))

df=pd.read_csv("/app/analysis/data/screens/raw/GSE177543_hek_ko_2_reads.tsv.gz", sep="\t")
frames.append(score(df,"Gene",["BrCov-ST1","BrCov-ST2","BrCov-ST3"],["D15-Cont1","D15-Cont2","D15-Cont3"],"GSE177543_HEK_ST_vs_D15"))
frames.append(score(df,"Gene",["BrCov-ND1","BrCov-ND2","BrCov-ND3"],["D15-Cont1","D15-Cont2","D15-Cont3"],"GSE177543_HEK_ND_vs_D15"))

df=pd.read_csv("/app/analysis/data/screens/raw/GSE177537_hek_ko_1_reads.tsv.gz", sep="\t")
frames.append(score(df,"Gene",["Cov-st-1","Cov-st-2","Cov-st-3","Cov-st-4"],["T0puro1","T0puro2","T0puro3","T0puro4"],"GSE177537_HEK_STvs_T0"))
frames.append(score(df,"Gene",["Cov-nd-0point1-1","Cov-nd-0point1-2","Cov-nd-0point1-3"],["T0puro1","T0puro2","T0puro3","T0puro4"],"GSE177537_HEK_ND0.1_vs_T0"))

df=pd.read_csv("/app/analysis/data/screens/raw/GSE177541_vero_e6_ko_reads.tsv.gz", sep="\t")
# gene symbols may be mixed with ensembl; keep as-is upper
frames.append(score(df,"Gene",["Cov-1_S4","Cov-2_S5","Cov-3_S6","Cov-4_S7"],["T0puro1_S1","T0puro2_S2","T0puro3_S3"],"GSE177541_Vero_Cov_vs_T0", min_total=10))

allf=pd.concat([show(r, FOCUS) for r in frames], ignore_index=True)
allf.to_csv(OUT/"focus_enrichment_summary.tsv", sep="\t", index=False)
pd.set_option("display.max_rows", 300)
pd.set_option("display.width", 220)
pd.set_option("display.float_format", lambda x: f"{x:.4f}")
print(allf.to_string(index=False))

# null: distribution of median LFC
print("\nNULL snapshots (median of gene median LFCs, sd):")
for r in frames:
    print(r.screen.iloc[0], "n", len(r), "median", r.median_lfc.median(), "p95", r.median_lfc.quantile(0.95), "p99", r.median_lfc.quantile(0.99), "max", r.median_lfc.max())
