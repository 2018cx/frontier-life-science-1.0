import glob,json
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
OUT="/app/analysis/tables"; G="/app/data/raw/gdc"
cpm=pd.read_pickle(OUT+"/tcga_brca_cpm.pkl"); genes=pd.read_csv(OUT+"/tcga_brca_genes.csv",index_col=0)
st={h["file_name"].split(".")[0]:h for h in json.load(open(G+"/expr_files.json"))}
# sample type from GDC manifest
import os
types={}
# rebuild from lib file + expression manifest via cn/meta is unreliable; use barcode suffix instead
def stype(s): return "tumor" if s.endswith("01A") or s.endswith("01B") or s.endswith("06A") else ("normal" if s.endswith("11A") else "metastatic")
stype_s=pd.Series({c:stype(c) for c in cpm.columns})
E=[g for g in cpm.index if g.startswith("ENSG00000141736")][0]; print(E)
# clinical
f=glob.glob(G+"/biotab/*/*clinical_patient*")[0]
clin=pd.read_csv(f,sep="\t",skiprows=[1],low_memory=False).set_index("bcr_patient_barcode")
clin=clin[~clin.index.duplicated()]
L=np.log2(cpm+1)
def erbb2x(s): 
    v=L.loc[E,s]; return v
df=pd.DataFrame({"sample":cpm.columns,"type":stype_s.values,"ERBB2_log2cpm":L.loc[E].values,"ERBB2_cpm":cpm.loc[E].values})
df["case"]=df["sample"].str[:12]
cols_c=["her2_status_by_ihc","her2_ihc_score","her2_fish_status","her2_copy_number","her2_cent17_ratio","er_status_by_ihc","pr_status_by_ihc","vital_status","death_days_to","last_contact_days_to"]
df=df.join(clin[cols_c],on="case")
print(clin.shape, clin.her2_status_by_ihc.value_counts(dropna=False).to_dict())
print(clin.her2_fish_status.value_counts(dropna=False).to_dict())
print(df.type.value_counts().to_dict())
df.to_csv(OUT+"/tcga_erbb2_sample_table.csv",index=False)
res={}
t=df[df.type=="tumor"]; n=df[df.type=="normal"]
u=stats.mannwhitneyu(t.ERBB2_log2cpm,n.ERBB2_log2cpm); 
res["tumor_vs_normal"]=(len(t),len(n),t.ERBB2_log2cpm.median(),n.ERBB2_log2cpm.median(),u.pvalue)
print("ERBB2 mRNA tumour vs adjacent normal: median log2CPM",t.ERBB2_log2cpm.median(),n.ERBB2_log2cpm.median(),"Mann-Whitney p",u.pvalue)
groups=[("IHC",df.her2_status_by_ihc)]
for name,col in [("IHC","her2_status_by_ihc"),("FISH","her2_fish_status")]:
    d=df[(df.type=="tumor")&df[col].notna()]
    print(name,d.groupby(col).ERBB2_log2cpm.agg(["count","median"]).round(2).to_dict())
    kw=stats.kruskal(*[g.ERBB2_log2cpm.values for _,g in d.groupby(col)]); print(name,"Kruskal-Wallis p",kw.pvalue)
    res[name]=(d[col].value_counts().to_dict(),kw.pvalue)
# ROC for IHC positive vs negative
d=df[(df.type=="tumor")&df.her2_status_by_ihc.isin(["Positive","Negative"])]
from sklearn.metrics import roc_auc_score
auc=roc_auc_score((d.her2_status_by_ihc=="Positive").astype(int),d.ERBB2_log2cpm); print("AUC ERBB2 mRNA -> IHC HER2+ (n=%d, %d pos)"%(len(d),(d.her2_status_by_ihc=="Positive").sum()),auc)
res["auc_ihc"]=(len(d),(d.her2_status_by_ihc=="Positive").sum(),auc)
d2=df[(df.type=="tumor")&df.her2_fish_status.isin(["Positive","Negative"])]
print("AUC ERBB2 mRNA -> FISH+",roc_auc_score((d2.her2_fish_status=="Positive").astype(int),d2.ERBB2_log2cpm),len(d2))
# CN
C=pd.read_csv(OUT+"/tcga_brca_cn_locus.csv"); T=C[C.type=="Primary Tumor"].drop_duplicates("sample").set_index("sample")
T["ERBB2_rel"]=T.ERBB2-T.genome_mean_cn
loc=[c for c in T.columns if c not in("file_id","sample","type","case","genome_mean_cn","n_genes","ERBB2_rel")]
# genes within the window only (positions between 39.0-40.5Mb) -> use columns present for all and not ERBB2/EGFR/ERBB3
win=[c for c in loc if c not in("ERBB2","EGFR","ERBB3") and (T[c]==T[c]).all()]
T["neighbour_mean_cn"]=T[win].mean(axis=1)
m=df.set_index("sample").ERBB2_log2cpm
j=T.join(m.rename("ERBB2_log2cpm")).join(df.set_index("sample").her2_fish_status).join(df.set_index("sample").her2_status_by_ihc).dropna(subset=["ERBB2_log2cpm","ERBB2"])
rho=stats.spearmanr(j.ERBB2,j.ERBB2_log2cpm); print("ERBB2 CN vs mRNA (tumours, n=%d) Spearman rho=%.3f p=%.2e"%(len(j),rho[0],rho[1]))
res["cn_mrna_rho"]=(len(j),rho[0],rho[1])
amp=j[j.ERBB2>=4]  # hmm threshold: define amplified as >= 4 copies? use IHC/FISH-defined instead
print("ERBB2 CN distribution (tumours):",j.ERBB2.value_counts().sort_index().to_dict())
for lab,sub in [("IHC+",j[j.her2_status_by_ihc=="Positive"]),("IHC-",j[j.her2_status_by_ihc=="Negative"])]:
    print(lab,"n=%d ERBB2 CN median %.1f, neighbour-gene CN median %.1f, genome mean %.2f, frac ERBB2 CN>=4: %.3f"%(len(sub),sub.ERBB2.median(),sub.neighbour_mean_cn.median(),sub.genome_mean_cn.median(),(sub.ERBB2>=4).mean()))
res["cn_by_ihc"]={lab:(len(sub),sub.ERBB2.median(),sub.neighbour_mean_cn.median(),sub.genome_mean_cn.median(),(sub.ERBB2>=4).mean()) for lab,sub in [("IHC+",j[j.her2_status_by_ihc=="Positive"]),("IHC-",j[j.her2_status_by_ihc=="Negative"])]}
print("FISH+",j[j.her2_fish_status=="Positive"].ERBB2.describe().round(1).to_dict())
# proportion of tumours HER2+ by IHC, FISH; survival
for k in ["tumor_vs_normal","auc_ihc","cn_mrna_rho","cn_by_ihc"]:
    print(k,res[k])
json.dump({k:(v if not isinstance(v,tuple) else list(v)) for k,v in res.items()},open(OUT+"/tcga_erbb2_summary.json","w"),default=str)
