import numpy as np,pandas as pd,json
from scipy import stats
from sklearn.mixture import GaussianMixture
D="/app/data/raw/depmap/"; OUT="/app/analysis/tables"
ge=pd.read_csv(D+"CRISPRGeneEffect.csv",index_col=0); ex=pd.read_csv(D+"OmicsExpressionProteinCodingGenesTPMLogp1.csv",index_col=0); mo=pd.read_csv(D+"Model.csv",index_col="ModelID")
ce=pd.read_csv(D+"AchillesCommonEssentialControls.csv"); ne=pd.read_csv(D+"AchillesNonessentialControls.csv")
print(ge.shape,ex.shape,mo.shape,ce.shape,ne.shape); print(ce.columns.tolist()[:3],ne.columns.tolist()[:3])
def col(df,sym):
    c=[c for c in df.columns if c.split(" (")[0]==sym]; return c[0]
gE=col(ge,"ERBB2"); xE=col(ex,"ERBB2")
common=ge.index.intersection(ex.index); print("models with GE+expression",len(common))
df=pd.DataFrame({"GE":ge.loc[common,gE],"expr":ex.loc[common,xE],"lineage":mo.loc[common,"OncotreeLineage"],"disease":mo.loc[common,"OncotreePrimaryDisease"],"name":mo.loc[common,"StrippedCellLineName"]})
df["subtype"]=mo.loc[common,"LegacyMolecularSubtype"].values
res={}
# 1 pan-cancer
r=stats.spearmanr(df.expr,df.GE); print("Pan-cancer ERBB2 expression vs CRISPR gene effect: n=%d rho=%.3f p=%.1e"%(len(df),*r)); res["pancancer"]=(len(df),r[0],r[1])
# 2 breast
b=df[df.lineage=="Breast"].dropna(); print("breast lines",len(b))
r=stats.spearmanr(b.expr,b.GE); print("Breast: rho=%.3f p=%.1e"%r); res["breast_rho"]=(len(b),r[0],r[1])
gm=GaussianMixture(2,random_state=0).fit(b.expr.values.reshape(-1,1)); lab=gm.predict(b.expr.values.reshape(-1,1)); hi=(lab==np.argmax(gm.means_.ravel()))
b=b.assign(her2_high=hi); thr=(b[b.her2_high].expr.min()+b[~b.her2_high].expr.max())/2
print("2-component GMM on ERBB2 log2(TPM+1): means",gm.means_.ravel().round(2),"high n=%d low n=%d; threshold %.2f"%(hi.sum(),(~hi).sum(),thr))
print(b[b.her2_high].sort_values("GE")[["name","expr","GE","subtype"]].round(2).to_string())
A=b[b.her2_high].GE; B=b[~b.her2_high].GE
u=stats.mannwhitneyu(A,B); print("ERBB2 gene effect HER2-high vs HER2-low breast: median %.2f vs %.2f, Mann-Whitney p=%.2e; frac GE<-0.5: %.2f vs %.2f"%(A.median(),B.median(),u.pvalue,(A<-0.5).mean(),(B<-0.5).mean()))
res["breast_groups"]=(int(hi.sum()),int((~hi).sum()),float(A.median()),float(B.median()),float(u.pvalue),float((A<-0.5).mean()),float((B<-0.5).mean()),float(thr))
# 3 genome-wide rank of ERBB2 dependency within each group (mean gene effect)
hi_ids=b[b.her2_high].index; lo_ids=b[~b.her2_high].index
G=ge.loc[ge.index.intersection(df.index)]
mean_hi=G.loc[hi_ids].mean().sort_values(); mean_lo=G.loc[lo_ids].mean().sort_values()
rank_hi=int(np.where(mean_hi.index==gE)[0][0])+1; rank_lo=int(np.where(mean_lo.index==gE)[0][0])+1
print("Rank of ERBB2 among %d genes by mean gene effect: HER2-high breast lines #%d (mean GE %.2f); HER2-low breast lines #%d (mean GE %.2f)"%(len(mean_hi),rank_hi,mean_hi[gE],rank_lo,mean_lo[gE]))
print("Top 15 genes in HER2-high breast lines:",[(c.split(" (")[0],round(v,2)) for c,v in mean_hi.head(15).items()])
res["rank"]=(len(mean_hi),rank_hi,float(mean_hi[gE]),rank_lo,float(mean_lo[gE]))
# 4 controls (gene symbols are taken from the first column of each control file)
ce_syms=set(ce['Gene'].astype(str)); ne_syms=set(ne['Gene'].astype(str))
ce_cols=[c for c in G.columns if c in ce_syms]; ne_cols=[c for c in G.columns if c in ne_syms]
print("control genes matched: common-essential %d, non-essential %d"%(len(ce_cols),len(ne_cols)))
v_hi_ce=G.loc[hi_ids,ce_cols].values.ravel(); v_hi_ne=G.loc[hi_ids,ne_cols].values.ravel()
print("HER2-high breast lines: gene effect median common-essential %.2f, non-essential %.2f, ERBB2 %.2f"%(np.nanmedian(v_hi_ce),np.nanmedian(v_hi_ne),A.median()))
res["controls"]=(float(np.nanmedian(v_hi_ce)),float(np.nanmedian(v_hi_ne)),float(A.median()))
# per-line percentile of ERBB2 relative to non-essential controls
pct=[(stats.percentileofscore(G.loc[i,ne_cols].dropna(),G.loc[i,gE])) for i in hi_ids]
print("ERBB2 percentile vs non-essential controls in HER2-high lines: median %.1f (range %.1f-%.1f)"%(np.median(pct),np.min(pct),np.max(pct))); res["pct_ne"]=(float(np.median(pct)),float(np.min(pct)),float(np.max(pct)))
# 5 selectivity: genes more essential in HER2-high vs HER2-low breast
diff=(G.loc[hi_ids].mean()-G.loc[lo_ids].mean()).sort_values()
sel_rank=int(np.where(diff.index==gE)[0][0])+1
print("Selectivity (mean GE HER2-high minus HER2-low breast): ERBB2 diff %.2f, rank #%d of %d (most selective = #1)"%(diff[gE],sel_rank,len(diff)))
print("Most selective 12:",[(c.split(" (")[0],round(v,2)) for c,v in diff.head(12).items()])
res["selectivity"]=(float(diff[gE]),sel_rank,int(len(diff)))
b.to_csv(OUT+"/depmap_breast_erbb2.csv"); pd.DataFrame({"gene":[c.split(" (")[0] for c in diff.index],"diff":diff.values}).to_csv(OUT+"/depmap_selectivity.csv",index=False)
json.dump(res,open(OUT+"/depmap_erbb2_summary.json","w"),default=str)
