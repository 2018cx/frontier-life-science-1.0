import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

eq=pd.read_csv("/app/analysis/eqtl/Artery_Tibial_chr12_1p95_2p45.tsv",sep="\t")
eq.columns=["variant","r2","pvalue","mtobj","gene","maf","gene_id","median_tpm",
            "beta","se","an","ac","chrom","position","ref","alt","type","rsid"]
fg=pd.read_csv("/app/analysis/finngen/I9_HYPTENS_chr12_region.tsv",sep="\t",
   names=["chrom","pos","ref","alt","rsids","nearest_genes","pval","mlogp","beta","sebeta","af","afc","afn"])
fg=fg[(fg.pos>=1950000)&(fg.pos<=2450000)]

fig,ax=plt.subplots(2,1,figsize=(10,7),sharex=True)
ax[0].scatter(eq.position/1e6,-np.log10(eq.pvalue),s=7,c="#c0392b",alpha=.7)
ax[0].set_ylabel("-log10 eQTL p\n(Artery Tibial, CACNA1C)")
ax[0].axhline(-np.log10(1e-5),ls="--",c="grey",lw=.8)
ax[0].set_title("CACNA1C cis region chr12 (GRCh38): GTEx v8 artery eQTL vs FinnGen R12 Hypertension")
for rs,c in [("rs2283275","k"),("rs11062078","k"),("rs1544502","b")]:
    r=eq[eq.rsid==rs]
    if len(r): ax[0].annotate(rs,(r.position.iloc[0]/1e6,-np.log10(r.pvalue).iloc[0]),fontsize=8,color=c)
ax[1].scatter(fg.pos/1e6,-np.log10(fg.pval),s=7,c="#2471a3",alpha=.7)
ax[1].axhline(-np.log10(5e-8),ls="--",c="red",lw=.8,label="genome-wide 5e-8")
ax[1].set_ylabel("-log10 GWAS p\n(Hypertension)")
ax[1].set_xlabel("position on chr12 (Mb)")
for rs in ["rs2283275","rs11062078","rs1544502"]:
    r=fg[fg.rsids==rs]
    if len(r):
        ax[1].annotate(rs,(r.pos.iloc[0]/1e6,-np.log10(r.pval).iloc[0]),fontsize=8)
        ax[1].scatter([r.pos.iloc[0]/1e6],[-np.log10(r.pval).iloc[0]],s=30,c="orange",zorder=5)
ax[1].legend(fontsize=8)
plt.tight_layout()
plt.savefig("/app/analysis/figs/regional_eqtl_hypertension.png",dpi=130)
print("saved figure")
