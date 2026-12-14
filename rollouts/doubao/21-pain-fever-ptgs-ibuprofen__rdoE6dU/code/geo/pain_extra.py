import gzip, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
exec(open("geo/array_pipeline.py").read().split('if __name__')[0])

# ---------- GSE65613 purified sensory neurons ----------
print("=== GSE65613 sensory neurons, CFA vs saline ===")
meta,tbl=load_series_matrix("geo/GSE65613_series_matrix.txt.gz")
titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]
g2t=dict(zip(gsms,titles))
annot=load_annot("geo/GPL6246.annot.gz")
med=gene_matrix(tbl,annot)
def grp(key): return [g for g,t in g2t.items() if key in t]
contrasts=[("CFA_muscle_vs_saline", grp("CFA muscle"), grp("Saline muscle")),
           ("CFA_paw_vs_saline", grp("CFA paw"), grp("Saline paw")),
           ("Acid_muscle_vs_saline", grp("Acid muscle"), grp("Saline muscle"))]
allres=[]
for label,c2,c1 in contrasts:
    d=welch_de(med,c1,c2); d["contrast"]=label; allres.append(d)
df=pd.concat(allres,ignore_index=True); df.to_csv("results/GSE65613_sensory_DE.csv",index=False)
tg=["Ptgs1","Ptgs2","Ptges","Ptger3","Tnf","Il1b","Il6","Nfkb1","Tlr4","Actb","Gapdh","Trpv1","Scn10a","Calca"]
sub=df[df.gene.isin(tg)]
print("\nlog2FC:\n",sub.pivot(index="gene",columns="contrast",values="log2FC").round(3).to_string())
print("\np:\n",sub.pivot(index="gene",columns="contrast",values="p").round(4).to_string())
print("\nFDR:\n",sub.pivot(index="gene",columns="contrast",values="fdr").round(3).to_string())

# ---------- GSE120596 human ibuprofen dental pain ----------
print("\n=== GSE120596 third-molar ibuprofen blood counts ===")
q=pd.read_csv("geo/GSE120596_Gene_quant.txt.gz",sep="\t")
q=q.dropna(subset=["geneSymbol"]).drop_duplicates("geneSymbol").set_index("geneSymbol").drop(columns=["geneID"])
q=q.apply(pd.to_numeric,errors="coerce")
# parse columns: class.subject.time
meta_cols=pd.Series(q.columns).str.extract(r"(?P<cls>[^.]+)\.(?P<subj>\d+)\.(?P<time>.+)")
meta_cols.index=q.columns
print(meta_cols.groupby(["cls","time"]).size())
lib=q.sum(axis=0); logcpm=np.log2(q.div(lib,axis=1)*1e6+0.5)
# paired baseline vs post-surgery_1 where both exist
rows=[]
for subj,gr in meta_cols.groupby("subj"):
    b=gr.index[gr.time=="baseline"].tolist(); p1=gr.index[gr.time=="post-surgery_1"].tolist()
    if b and p1:
        rows.append((subj, gr.cls.iloc[0], b[0], p1[0]))
pairs=pd.DataFrame(rows,columns=["subj","cls","base","post1"])
print("paired subjects:",len(pairs), pairs.cls.value_counts().to_dict())
base=logcpm[pairs.base]; post=logcpm[pairs.post1]; base.columns=pairs.subj; post.columns=pairs.subj
diff=post-base
t,p=stats.ttest_1samp(diff,0,axis=1)
res=pd.DataFrame({"gene":diff.index,"log2FC":diff.mean(axis=1).values,"p":p})
res["fdr"]=bh(res.p.fillna(1).values); res=res.sort_values("p").reset_index(drop=True)
res.to_csv("results/GSE120596_ibuprofen_pairedDE.csv",index=False)
for gene in ["PTGS1","PTGS2","PTGES","PTGER3","TNF","IL1B","IL6","ACTB","GAPDH","TLR4","NFKB1"]:
    if gene in res.gene.values:
        r=res[res.gene==gene].iloc[0]
        rank=res.index[res.gene==gene][0]+1
        print(f"{gene:7s} log2FC={r.log2FC:7.3f} p={r.p:.4g} FDR={r.fdr:.4g} rank={rank}/{len(res)}")
# responder-group interaction on PTGS2
diff2=diff.copy(); diff2.columns=pairs.cls.values
for gene in ["PTGS2","IL6","PTGS1"]:
    if gene in diff2.index:
        vals={c:diff2.loc[gene,diff2.columns==c].values for c in diff2.columns.unique()}
        print(gene,"mean paired log2FC by class:",{k:np.round(v,3) for k,v in vals.items()})
