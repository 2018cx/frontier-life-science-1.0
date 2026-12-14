import gzip, json
import numpy as np, pandas as pd
from io import StringIO
from scipy import stats

def load_series_matrix(path):
    meta={}; table=[]; intable=False
    with gzip.open(path,"rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"): intable=True; continue
            if line.startswith("!series_matrix_table_end"): intable=False; continue
            if intable: table.append(line)
            elif line.startswith("!"):
                k,_,rest=line.partition("\t")
                meta.setdefault(k,[]).append([x.strip('"') for x in rest.rstrip("\n").split("\t")])
    tbl=pd.read_csv(StringIO("".join(table)), sep="\t", index_col=0, quotechar='"', low_memory=False)
    tbl.index=tbl.index.astype(str)
    return meta, tbl

def load_annot(path):
    with gzip.open(path,"rt") as f:
        lines=iter(l for l in f if not l.startswith(("!","^")))
        next(lines); m={}
        for line in lines:
            p=line.rstrip("\n").split("\t")
            if len(p)<4: continue
            sym=p[2].split(" /// ")[0].strip()
            if sym: m[p[0]]=(sym,p[3])
        return m

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n)
    r=p[o]*n/(np.arange(n)+1); r=np.minimum.accumulate(r[::-1])[::-1]
    q[o]=np.clip(r,0,1); return q

def gene_matrix(tbl, annot):
    sym=pd.Series({i: annot.get(i,("",""))[0] for i in tbl.index})
    e=tbl.apply(pd.to_numeric,errors="coerce")
    e=e.loc[sym[sym!=""].index]
    e.index=sym[sym!=""].values
    if np.nanmedian(e.values)>25:
        e=np.log2(e+1)
        print("  applied log2(x+1)")
    return e.groupby(e.index).median()

def welch_de(med, c1, c2):
    a=med[c1]; b=med[c2]; rows=[]
    for g in med.index:
        x=a.loc[g].dropna().values; y=b.loc[g].dropna().values
        if len(x)<2 or len(y)<2: continue
        t,p=stats.ttest_ind(x,y,equal_var=False)
        rows.append((g, float(np.mean(y)-np.mean(x)), float(p), float(np.mean(x)), float(np.mean(y))))
    df=pd.DataFrame(rows,columns=["gene","log2FC","p","mean1","mean2"])
    df["fdr"]=bh(df["p"].values)
    return df.sort_values("p").reset_index(drop=True)

def show(df, genes, label):
    sub=df[df.gene.isin(genes)].copy()
    sub["rank"]=sub.index+1
    sub["total_tested"]=len(df)
    print(f"\n### {label} (n genes={len(df)})")
    print(sub.to_string(index=False))
    sub.to_csv(f"results/{label}_targets.csv",index=False)
    return sub

if __name__=="__main__":
    TARGETS_H=["PTGS1","PTGS2","PTGES","PTGER3","TNF","IL1B","IL6","NFKB1","TLR4","ACTB","GAPDH"]
    TARGETS_M=["Ptgs1","Ptgs2","Ptges","Ptger3","Tnf","Il1b","Il6","Nfkb1","Tlr4","Actb","Gapdh","Trpv1","Scn10a","Calca"]

    # ---------- GSE24431 rat DRG naive vs CFA ----------
    print("=== GSE24431 rat DRG CFA ===")
    meta,tbl=load_series_matrix("geo/GSE24431_series_matrix.txt.gz")
    titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]
    g2t=dict(zip(gsms,titles))
    annot=load_annot("geo/GPL4135.annot.gz")
    med=gene_matrix(tbl,annot)
    c1=[g for g,t in g2t.items() if "naive" in t]; c2=[g for g,t in g2t.items() if "CFA" in t]
    df=welch_de(med,c1,c2); df.to_csv("results/GSE24431_ratDRG_CFA_DE.csv",index=False)
    show(df,[t.capitalize() for t in TARGETS_M],"GSE24431_ratDRG_CFA")

    # ---------- GSE221834 mouse Nav1.8 CFA ipsi vs contra ----------
    print("\n=== GSE221834 mouse Nav1.8 CFA ===")
    meta,tbl=load_series_matrix("geo/GSE221834_series_matrix.txt.gz")
    titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]
    g2t=dict(zip(gsms,titles))
    annot=load_annot("geo/GPL6246.annot.gz")
    med=gene_matrix(tbl,annot)
    c1=[g for g,t in g2t.items() if "CFA Contralateral" in t]
    c2=[g for g,t in g2t.items() if "CFA Ipsilateral" in t]
    print(" groups:",len(c1),len(c2))
    df=welch_de(med,c1,c2); df.to_csv("results/GSE221834_Nav18_CFA_DE.csv",index=False)
    show(df,TARGETS_M,"GSE221834_Nav18_CFA")

    # ---------- GSE3284 human endotoxemia time course ----------
    print("\n=== GSE3284 human endotoxemia (GPL96) ===")
    meta,tbl=load_series_matrix("geo/GSE3284-GPL96_series_matrix.txt.gz")
    titles=meta["!Sample_title"][0]; gsms=meta["!Sample_geo_accession"][0]
    g2t=dict(zip(gsms,titles))
    import re
    hours={g:int(re.search(r"Lysis_(\d+)_",t).group(1)) for g,t in g2t.items()}
    print(" hour counts:", pd.Series(hours).value_counts().sort_index().to_dict())
    annot=load_annot("geo/GPL96.annot.gz")
    med=gene_matrix(tbl,annot)
    base=[g for g,h in hours.items() if h==0]
    allres=[]
    for hr in [2,4,6,9,24]:
        c2=[g for g,h in hours.items() if h==hr]
        d=welch_de(med,base,c2); d["time_h"]=hr
        allres.append(d)
    tc=pd.concat(allres,ignore_index=True); tc.to_csv("results/GSE3284_endotoxemia_timeDE.csv",index=False)
    sub=tc[tc.gene.isin(TARGETS_H)].copy()
    print(sub.pivot_table(index="gene",columns="time_h",values="log2FC").round(3).to_string())
    print("\np-values:")
    print(sub.pivot_table(index="gene",columns="time_h",values="p").round(4).to_string())
    print("\nFDR:")
    print(sub.pivot_table(index="gene",columns="time_h",values="fdr").round(4).to_string())
    sub.to_csv("results/GSE3284_endotoxemia_targets.csv",index=False)
