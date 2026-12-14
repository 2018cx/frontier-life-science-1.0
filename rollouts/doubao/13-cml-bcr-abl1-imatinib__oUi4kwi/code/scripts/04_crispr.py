"""DepMap 24Q2 Chronos CRISPR dependency: ABL1/BCR essentiality vs BCR-ABL1 fusion status."""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
D="/app/analysis/data/depmap"
ge=pd.read_csv(f"{D}/CRISPRGeneEffect_full.csv",index_col=0).T
ge.index=[g.split(" (")[0] for g in ge.index]
fus=pd.read_csv(f"{D}/OmicsFusionFiltered.csv")
model=pd.read_csv(f"{D}/Model.csv").set_index("ModelID")
fused=set(fus[fus.FusionName.isin(["BCR--ABL1","ABL1--BCR"])].ModelID)
cols=[c for c in ge.columns]
fcols=[c for c in cols if c in fused]
print("CRISPR models:",len(cols),"| fusion+ models with screens:",len(fcols))
def cliffs(a,b):
    a,b=np.asarray(a),np.asarray(b)
    gt=sum((x>b).sum() for x in a); lt=sum((x<b).sum() for x in a)
    return (gt-lt)/(len(a)*len(b))
def gene_report(gene):
    r=ge.loc[gene].dropna()
    f=r[r.index.isin(fused)]; nf=r[~r.index.isin(fused)]
    u=mannwhitneyu(f,nf,alternative="two-sided")
    # myeloid-matched
    mye=[c for c in r.index if model.loc[c,"OncotreeLineage"]=="Myeloid"] if gene else None
    rm=r[r.index.isin(mye)]; fm=rm[rm.index.isin(fused)]; nm=rm[~rm.index.isin(fused)]
    um=mannwhitneyu(fm,nm,alternative="two-sided")
    print(f"{gene:8s} fused med={f.median():7.3f} (n={len(f)}) | rest med={nf.median():7.3f} (n={len(nf)}) "
          f"| p={u.pvalue:.2e} delta={cliffs(f,nf):+.3f} || myeloid p={um.pvalue:.1e} delta={cliffs(fm,nm):+.3f} (n {len(fm)}/{len(nm)})")
for g in ["ABL1","BCR","KIT","PDGFRA","PDGFRB","SRC","EGFR","BRAF","RPL8","RPS6","POLR2A","HPRT1"]:
    if g in ge.index: gene_report(g)
# genome-wide ranking: which genes are most selectively essential in fused lines?
stat=[]
for gene in ge.index:
    r=ge.loc[gene].dropna()
    f=r[r.index.isin(fused)]; nf=r[~r.index.isin(fused)]
    if len(f)>=8:
        stat.append((gene,f.median()-nf.median(),f.median(),nf.median()))
rk=pd.DataFrame(stat,columns=["gene","median_diff","fused_med","rest_med"]).sort_values("median_diff")
rk["rank_most_fusion_dependent"]=range(1,len(rk)+1)
print("\ngenes ranked by fused-minus-rest Chronos difference (most negative = fusion-selective dependency), top 12:")
print(rk.head(12).to_string(index=False))
print("\nABL1 rank:",int(rk[rk.gene=='ABL1'].iloc[0,4]),"of",len(rk),"| BCR rank:",int(rk[rk.gene=='BCR'].iloc[0,4]))
# fused-line ABL1 values individually
sub=pd.DataFrame({"ABL1_effect":ge.loc["ABL1",fcols]}).join(model[["CellLineName","OncotreeSubtype"]])
print("\nABL1 Chronos effect in each fused line:")
print(sub.sort_values("ABL1_effect").to_string())
# DepMap dependency threshold context: common-essential distribution vs ABL1 in fused lines
ce=pd.read_csv(f"{D}/AchillesCommonEssentialControls.csv").Gene.str.replace(r" \(\d+\)","",regex=True)
ne=pd.read_csv(f"{D}/AchillesNonessentialControls.csv").Gene.str.replace(r" \(\d+\)","",regex=True)
ce_v=ge.loc[ge.index.isin(ce)].median().median(); ne_v=ge.loc[ge.index.isin(ne)].median().median()
print(f"\nbenchmark medians: common-essential genes {ce_v:.3f} | non-essential genes {ne_v:.3f} | ABL1 fused {ge.loc['ABL1',fcols].median():.3f}")
rk.to_csv("/app/analysis/output/crispr_fusion_ranking.csv",index=False)
