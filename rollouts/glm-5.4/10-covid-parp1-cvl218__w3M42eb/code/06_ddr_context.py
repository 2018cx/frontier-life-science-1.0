"""Is there a DNA-damage / oxidative-stress signature (the triggers of PARP1 catalytic activation)
in infected lung cells and in patient blood? Uses the DE tables produced by 02 and 04."""
import numpy as np, pandas as pd
from scipy import stats
TAB = "/app/analysis/tables/"
DDR = ["ATM","ATR","CHEK1","CHEK2","TP53BP1","H2AFX","MDC1","BRCA1","RAD51","GADD45A","DDIT3","CDKN1A",
       "POLK","POLD1","RPA1","RPA2","RPA3","FEN1","LIG1","PCNA","MSH2","MSH6","MLH1","OGG1","NTHL1",
       "NEIL1","MPG","APEX1"]
OXI = ["NQO1","HMOX1","GCLC","GCLM","TXNRD1","SRXN1","SLC7A11","NOS2","NOX4","CYBB","SOD2","FTL","FTH1"]
rows = []
files = {"GSE147507_NHBE_SARSvsMock": "DE_GSE147507_NHBE_SARSvsMock.tsv",
         "GSE147507_Calu3_SARSvsMock": "DE_GSE147507_Calu3_SARSvsMock.tsv",
         "GSE147507_A549ACE2_SARSvsMock": "DE_GSE147507_A549ACE2_SARSvsMock.tsv",
         "GSE147507_NHBE_IAVvsMock": "DE_GSE147507_NHBE_IAVvsMock.tsv",
         "GSE157103_COVID_vs_nonCOVID": "DE_GSE157103_COVID_vs_nonCOVID.tsv",
         "GSE157103_ICU_vs_nonICU": "DE_GSE157103_ICU_vs_nonICU.tsv",
         "GSE152418_COVID_vs_Healthy": "DE_GSE152418_COVID_vs_Healthy.tsv"}
out = []
for lab, f in files.items():
    try:
        d = pd.read_csv(TAB + f, sep="\t", index_col=0)
    except FileNotFoundError:
        continue
    for name, genes in [("DDR", DDR), ("oxidative_stress", OXI)]:
        g = [x for x in genes if x in d.index]
        lfc = d.loc[g, "log2FoldChange"]
        # compare with all tested genes (competitive background)
        bg = d["log2FoldChange"].dropna()
        t = stats.ttest_1samp(lfc.dropna(), 0).statistic
        null = [stats.ttest_1samp(bg.sample(len(lfc), random_state=s), 0).statistic for s in range(2000)]
        p = (np.sum(np.abs(null) >= abs(t)) + 1) / 2001
        out.append(dict(contrast=lab, gene_set=name, n_genes=len(lfc), mean_log2FC=lfc.mean(), median_log2FC=lfc.median(),
                        frac_up=(lfc > 0).mean(), t_vs_random_gene_sets=t, p_perm=p))
        for x in g:
            rows.append(dict(contrast=lab, gene_set=name, gene=x, log2FC=d.loc[x, "log2FoldChange"], padj=d.loc[x, "padj"]))
r = pd.DataFrame(out); r.to_csv(TAB + "ddr_oxidative_summary.csv", index=False)
pd.DataFrame(rows).to_csv(TAB + "ddr_oxidative_genes.csv", index=False)
pd.set_option("display.width", 200)
print(r.round(3).to_string())
print(pd.DataFrame(rows).query("gene in ['CDKN1A','DDIT3','ATM','CHEK1','H2AFX','NQO1','HMOX1','GCLC','SLC7A11','NOS2','FTL','FTH1']")
      .pivot(index="gene", columns="contrast", values="log2FC").round(2).to_string())
