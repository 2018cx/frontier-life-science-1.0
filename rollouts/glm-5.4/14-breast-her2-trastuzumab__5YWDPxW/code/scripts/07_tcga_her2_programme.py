import pandas as pd,numpy as np
from scipy import stats
from statsmodels.stats.multitest import multipletests
T="/app/analysis/tables"
df=pd.read_csv(T+"/tcga_erbb2_sample_table.csv")
t=df[(df.type=="tumor")&df.her2_status_by_ihc.isin(["Positive","Negative"])].copy()
thr=t.ERBB2_log2cpm.quantile(0.90); top=t[t.ERBB2_log2cpm>=thr]
print("top decile of ERBB2 mRNA (>= %.2f log2CPM): n=%d, IHC+ %d (%.1f%% of decile); sensitivity for IHC+ %.2f"%(thr,len(top),(top.her2_status_by_ihc=="Positive").sum(),100*(top.her2_status_by_ihc=="Positive").mean(),(top.her2_status_by_ihc=="Positive").sum()/(t.her2_status_by_ihc=="Positive").sum()))
c=pd.read_pickle(T+"/tcga_brca_cpm.pkl"); g=pd.read_csv(T+"/tcga_brca_genes.csv",index_col=0).loc[c.index]
L=np.log2(c+1); pc=(g.gene_type.values=="protein_coding"); names=g.gene_name.values[pc]; Lp=L[pc]
E=[i for i in L.index if i.startswith("ENSG00000141736")][0]; ei=list(L.index[pc]).index(E)
pos=t[t.her2_status_by_ihc=="Positive"]["sample"]; neg=t[t.her2_status_by_ihc=="Negative"]["sample"]
rk=(Lp[pos+ [c for c in []]].rank(ascending=False)/pc.sum()) if False else (Lp[pos].rank(ascending=False)/Lp.shape[0])
rn=Lp[neg].rank(ascending=False)/Lp.shape[0]
print("ERBB2 expression percentile among protein-coding genes: IHC+ median %.4f, IHC- median %.4f"%(rk.loc[E].median(),rn.loc[E].median()))
a=Lp[pos].values; b=Lp[neg].values; lfc=a.mean(1)-b.mean(1); tt=stats.ttest_ind(a,b,axis=1,equal_var=False).pvalue
ok=~np.isnan(tt); q=np.full_like(tt,np.nan); q[ok]=multipletests(tt[ok],method="fdr_bh")[1]; sig=(q<0.01)&(np.abs(lfc)>1)
print("IHC+ vs IHC- tumours: genes with FDR<0.01 and |log2FC|>1: %d up, %d down; ERBB2 log2FC %.2f, rank by log2FC among upregulated genes: %d"%( (sig&(lfc>0)).sum(),(sig&(lfc<0)).sum(),lfc[ei],(lfc>lfc[ei]).sum()+1))
o=np.argsort(-lfc)[:25]; print("top 25 up in IHC+:",list(names[o]))
o=np.argsort(lfc)[:15]; print("top 15 down in IHC+:",list(names[o]))
pd.DataFrame({"gene":names,"log2fc_IHCpos_vs_neg":lfc,"fdr":q}).to_csv(T+"/tcga_ihcpos_vs_neg_de.csv",index=False)
