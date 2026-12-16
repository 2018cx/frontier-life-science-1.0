"""GSE164788: ReNcell VM (human neural progenitor-derived neural/glial cells) treated with 84 drugs.
Crizotinib: 3x 1 uM + 3x 10 uM, all in batch dge2. Controls: 12 DMSO in dge2, 11 in dge1."""
import sys, json
import pandas as pd, numpy as np
from scipy import stats

OUT="/app/analysis/tables/"
mat=pd.read_pickle(OUT+"GSE164788_counts.pkl")
meta=pd.read_csv(OUT+"GSE164788_sample_metadata.csv", index_col=0)
meta["sample_name"]=meta["title"].str.split(" ").str[0]
meta=meta.set_index("sample_name")
sym=json.load(open(OUT+"GSE164788_ensg2symbol.json"))
mat=mat[meta.index]
# gene-level collapse to symbol (sum counts of ENSGs sharing a symbol)
mat_sym=mat.copy(); mat_sym.index=[sym.get(g, g) for g in mat.index]
mat_sym=mat_sym.groupby(level=0).sum()
print("symbol-level matrix:", mat_sym.shape)
mat_sym.to_pickle(OUT+"GSE164788_counts_symbol.pkl")

lib=mat_sym.sum(axis=0)
cpm=mat_sym.div(lib, axis=1)*1e6
log=np.log2(cpm+1.0)
log.to_pickle(OUT+"GSE164788_log2cpm.pkl")
meta["libsize"]=lib; meta["n_genes"]=(mat_sym>0).sum(axis=0)
meta.to_csv(OUT+"GSE164788_sample_metadata_full.csv")

# QC: low-depth samples
print("\nsamples with libsize<100k:", int((meta.libsize<100000).sum()), "of", len(meta))
print(meta.groupby("drug_treatment").agg(n=("libsize","size"), median_lib=("libsize","median"), median_genes=("n_genes","median")).sort_values("median_lib").head(15).to_string())

# ---- differential expression helper: drug vs batch-matched DMSO ----
def signature(drug, conc, batch=None, min_expr=1.0, min_lib=50000):
    sel=meta[(meta.drug_treatment==drug) & (meta.drug_concentration_um==conc)] if conc is not None else meta[meta.drug_treatment==drug]
    sel=sel[sel.libsize>=min_lib]
    if len(sel)<2: return None
    b=sel.batch.iloc[0] if batch is None else batch
    ctrl=meta[(meta.drug_treatment=="dmso") & (meta.batch==b) & (meta.libsize>=min_lib)]
    if len(ctrl)<3: return None
    X=log
    keep=(X[ctrl.index].mean(axis=1)>=min_expr) | (X[sel.index].mean(axis=1)>=min_expr)
    a=X.loc[keep, sel.index].values; c=X.loc[keep, ctrl.index].values
    mean_a=a.mean(axis=1); mean_c=c.mean(axis=1)
    lfc=mean_a-mean_c
    # pooled t-test
    n1,n2=a.shape[1],c.shape[1]
    s2=((a.var(axis=1,ddof=1)*(n1-1))+(c.var(axis=1,ddof=1)*(n2-1)))/(n1+n2-2)
    se=np.sqrt(s2*(1/n1+1/n2))+1e-9
    t=lfc/se
    return pd.DataFrame({"lfc":lfc,"t":t,"mean_drug":mean_a,"mean_ctrl":mean_c}, index=X.index[keep])

# ---- crizotinib ----
res={}
for conc in [1.0, 10.0]:
    sel=meta[(meta.drug_treatment=="crizotinib") & (meta.drug_concentration_um==conc)]
    res[f"crizotinib_{conc}uM_samples"]=dict(n=int(len(sel)), libsize=[int(x) for x in sel.libsize],
                                              n_genes=[int(x) for x in sel.n_genes])
    print(f"\ncrizotinib {conc} uM: n={len(sel)} libsizes={list(sel.libsize)} detected_genes={list(sel.n_genes)}")
sig1=signature("crizotinib", 1.0)
sig10=signature("crizotinib", 10.0)
print("1uM signature genes:", sig1.shape if sig1 is not None else None)
print("10uM signature genes:", sig10.shape if sig10 is not None else None)
if sig1 is not None: sig1.to_csv(OUT+"GSE164788_crizotinib_1uM_signature.csv")
if sig10 is not None: sig10.to_csv(OUT+"GSE164788_crizotinib_10uM_signature.csv")

genes=["GLS","GLS2","GFAP","AQP4","S100B","VIM","SLC1A2","SLC1A3","GLUL","ALDH1L1","GJA1","CLU","CST3","APOE","SERPINA3","C3",
       "GRIN1","GRIN2A","GRIN2B","GRIA1","GRIA2","GRIA3","GRIA4","GRM5","CAMK2A","CACNA1A","NOS1","SNAP25","SYT1","MAP2","TUBB3",
       "RBFOX3","NES","SOX2","PAX6","DCX","SLC1A1","GAD1","GAD2","SLC17A7","TREM2","AIF1","PTPRC","MBP","OLIG2","PDGFRA"]
rows=[]
for g in genes:
    r1=sig1.loc[g] if sig1 is not None and g in sig1.index else None
    r10=sig10.loc[g] if sig10 is not None and g in sig10.index else None
    rows.append(dict(gene=g,
        lfc_1uM=(float(r1.lfc) if r1 is not None else np.nan), t_1uM=(float(r1.t) if r1 is not None else np.nan),
        mean_ctrl_1uM=(float(r1.mean_ctrl) if r1 is not None else np.nan),
        lfc_10uM=(float(r10.lfc) if r10 is not None else np.nan), t_10uM=(float(r10.t) if r10 is not None else np.nan)))
df_g=pd.DataFrame(rows)
df_g.to_csv(OUT+"GSE164788_crizotinib_target_genes.csv", index=False)
print("\nCrizotinib effects on selected genes (log2 fold-change vs batch-matched DMSO):")
print(df_g.to_string(index=False))
res["target_genes"]=df_g.to_dict("records")
json.dump(res, open(OUT+"GSE164788_crizotinib_summary.json","w"), indent=1, default=float)
print("\nDONE drug screen part 1")
