import pandas as pd, numpy as np, json, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size":8})
genes=[("CALCA / CALCB region","CALCA","hg38",11),("CALCRL","CALCRL","hg38",2),("RAMP1","RAMP1","hg38",2),]
fg=pd.read_csv("/app/analysis/tables/link1_finngen_loci_1Mb.csv.gz"); uk=pd.read_csv("/app/analysis/tables/link1_ukb_loci_1Mb.csv.gz")
# gene coordinates (GRCh38 from Ensembl; GRCh37 for TRPM8 taken from UCSC refGene)
import glob
def coords(build,g):
    for f in glob.glob(f"/app/data/raw/ucsc/refGene_{build}_chr*.json"):
        for r in json.load(open(f))["refGene"]:
            if r["name2"]==g: yield (r["txStart"]+1,r["txEnd"])
c38={g:(min(a for a,b in coords("hg38",g)),max(b for a,b in coords("hg38",g))) for _,g,_,_ in genes}
c38["CALCB"]=(min(a for a,b in coords("hg38","CALCB")),max(b for a,b in coords("hg38","CALCB")))
c37={g:(min(a for a,b in coords("hg19",g)),max(b for a,b in coords("hg19",g))) for _,g,_,_ in genes}
c37["CALCB"]=(min(a for a,b in coords("hg19","CALCB")),max(b for a,b in coords("hg19","CALCB")))
fig,axes=plt.subplots(3,2,figsize=(9,7),sharey="col")
for i,(title,g,b,ch) in enumerate(genes):
    s,e=c38[g]; m=(fg.pos>s-500_000)&(fg.pos<e+500_000); d=fg[m]; pos=(d.pos-(s+e)/2)/1000
    axes[i,0].scatter(pos[d.af_alt>0.01],-np.log10(d.pval[d.af_alt>0.01]),s=3,c="#2b6ca3",label="AF>1%")
    axes[i,0].scatter(pos[d.af_alt<=0.01],-np.log10(d.pval[d.af_alt<=0.01]),s=2,c="#bbbbbb",label="AF<=1%")
    axes[i,0].axvspan((s-(s+e)/2)/1000,(e-(s+e)/2)/1000,color="orange",alpha=.3); axes[i,0].axhline(-np.log10(5e-8),c="r",ls="--",lw=.6)
    if g=="CALCA":
        for a_,c_,b_ in ((axes[i,0],"#2ca02c","hg38"),(axes[i,1],"#2ca02c","hg19")):
            s2,e2=(c38 if b_=="hg38" else c37)["CALCB"]; mid=(s+e)/2 if b_=="hg38" else (c37[g][0]+c37[g][1])/2
            a_.axvspan((s2-mid)/1000,(e2-mid)/1000,color=c_,alpha=.25)
    axes[i,0].set_title(f"{title}: FinnGen R13 G6_MIGRAINE (GRCh38, 28,504 cases)",fontsize=8)
    s,e=c37[g]; m=(uk.base_pair_location>s-500_000)&(uk.base_pair_location<e+500_000); d=uk[m]; pos=(d.base_pair_location-(s+e)/2)/1000
    af=d.effect_allele_frequency
    axes[i,1].scatter(pos[af>0.01],-np.log10(d.p_value[af>0.01]),s=3,c="#2b6ca3"); axes[i,1].scatter(pos[af<=0.01],-np.log10(d.p_value[af<=0.01]),s=2,c="#bbbbbb")
    axes[i,1].axvspan((s-(s+e)/2)/1000,(e-(s+e)/2)/1000,color="orange",alpha=.3); axes[i,1].axhline(-np.log10(5e-8),c="r",ls="--",lw=.6)
    axes[i,1].set_title(f"{title}: UK Biobank GCST90468142 (GRCh37, 394,626)",fontsize=8)
    for j in (0,1):
        axes[i,j].set_xlabel("distance from gene midpoint (kb)"); axes[i,j].set_xlim(-500,500)
    axes[i,0].set_ylabel("-log10 p")
axes[0,0].legend(fontsize=6,loc="upper left")
plt.tight_layout(); plt.savefig("/app/analysis/figures/link1_loci_finngen_ukb.png",dpi=130)
# gene-based statistics: genome-wide distribution of -log10 Simes p with CGRP genes marked
Rf=pd.read_csv("/app/analysis/tables/link1_finngen_gene_stats.csv.gz",index_col=0); Ru=pd.read_csv("/app/analysis/tables/link1_ukb_gene_stats.csv.gz",index_col=0)
fig,ax=plt.subplots(1,2,figsize=(8,3.2))
marks={"CALCA":"#d62728","CALCB":"#ff7f0e","CALCRL":"#1f77b4","RAMP1":"#2ca02c","TRPM8":"#7f7f7f","PRDM16":"#7f7f7f","LRP1":"#7f7f7f"}
for a,R,lab in ((ax[0],Rf,"FinnGen R13 G6_MIGRAINE"),(ax[1],Ru,"UK Biobank GCST90468142")):
    v=np.sort(R.neglog10_simes.values)[::-1]; n=len(v)
    a.plot(np.arange(1,n+1),v,"k-",lw=.7)
    for g,c in marks.items():
        if g in R.index:
            r=int((R.neglog10_simes>R.loc[g,"neglog10_simes"]).sum())+1
            a.scatter([r],[R.loc[g,"neglog10_simes"]],c=c,s=22,zorder=3)
            a.annotate(g,(r,R.loc[g,"neglog10_simes"]),fontsize=6,xytext=(4,-8 if g in ("CALCB",) else 3),textcoords="offset points",color="k")
    a.set_xscale("log"); a.set_xlim(1,n); a.set_xlabel(f"gene rank (of {n}) by Simes-combined p"); a.set_ylabel("-log10 Simes p"); a.set_title(lab,fontsize=9)
    a.axhline(-np.log10(0.05/n),c="r",ls="--",lw=.6); a.text(2,-np.log10(0.05/n)+.15,"Bonferroni 0.05",fontsize=6,color="r")
plt.tight_layout(); plt.savefig("/app/analysis/figures/link1_gene_ranks.png",dpi=130)
print("figures written")
