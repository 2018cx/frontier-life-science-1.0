import gzip, warnings
import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")

def bh(p):
    p=np.asarray(p,float); n=len(p); o=np.argsort(p); q=np.empty(n)
    r=p[o]*n/(np.arange(n)+1); r=np.minimum.accumulate(r[::-1])[::-1]
    q[o]=np.clip(r,0,1); return q

def entrez_map(fn):
    m={}
    with gzip.open(fn,"rt") as f:
        next(f)
        for line in f:
            p=line.rstrip("\n").split("\t")
            if len(p)>2: m[p[1]]=p[2]
    return m

def de(df, c1, c2):
    a=df[c1].astype(float); b=df[c2].astype(float)
    t,p=stats.ttest_ind(b, a, equal_var=False, axis=1)
    out=pd.DataFrame({"gene":df.index,"log2FC":(b.mean(axis=1)-a.mean(axis=1)).values,"p":p})
    out["fdr"]=bh(out.p.fillna(1).values)
    return out.sort_values("p").reset_index(drop=True)

# ---------------- GSE333270 THP-1 ----------------
df=pd.read_csv("geo/GSE333270_log2_gene_count.tsv.gz",sep="\t").rename(columns={"gene":"entrez"})
df["symbol"]=df.entrez.astype(str).map(entrez_map("geo/Homo_sapiens.gene_info.gz"))
df=df.dropna(subset=["symbol"]).drop_duplicates("symbol").set_index("symbol").drop(columns=["entrez"])
C={k:[c for c in df.columns if tag in c] for k,tag in [
    ("wt0","WT-LPS-DMSO-0-"),("wt6","WT-LPS-DMSO-6-"),("wt12","WT-LPS-DMSO-12-"),
    ("wt24","WT-LPS-DMSO-24-"),("ctrl0","WT-control-0-"),("dmso24","WT-DMSO-24-")]}
print({k:len(v) for k,v in C.items()})
allres=[]
for c2 in ["wt6","wt12","wt24"]:
    d=de(df,C["wt0"],C[c2]); d["contrast"]=c2+"_vs_0"; allres.append(d)
d=de(df,C["dmso24"],C["wt24"]); d["contrast"]="LPS24_vs_DMSO24"; allres.append(d)
tc=pd.concat(allres,ignore_index=True); tc.to_csv("results/GSE333270_THP1_DE.csv",index=False)
tg=["PTGS1","PTGS2","PTGES","PTGER3","TNF","IL1B","IL6","NFKB1","TLR4","ACTB","GAPDH","MYD88"]
sub=tc[tc.gene.isin(tg)]
print("\nlog2FC:\n", sub.pivot(index="gene",columns="contrast",values="log2FC").round(3).to_string())
print("\np:\n", sub.pivot(index="gene",columns="contrast",values="p").round(5).to_string())
print("\nFDR:\n", sub.pivot(index="gene",columns="contrast",values="fdr").round(5).to_string())
for con in ["wt6_vs_0","wt12_vs_0","wt24_vs_0","LPS24_vs_DMSO24"]:
    d=tc[tc.contrast==con].sort_values("log2FC",ascending=False).reset_index(drop=True)
    r=d.index[d.gene=="PTGS2"][0]+1
    print(f"PTGS2 FC rank [{con}]: {r}/{len(d)} top {100*r/len(d):.2f}% ; PTGS1 rank {d.index[d.gene=='PTGS1'][0]+1}")
# baseline control: PTGS2 in unstimulated vs t0 stimulated (targets only)
base=df.loc[tg, C["ctrl0"]+C["wt0"]]
print("\nbaseline log2 values (mean): ctrl0=%.2f  LPS-t0=%.2f (PTGS2)"%(
    df.loc["PTGS2",C["ctrl0"]].astype(float).mean(), df.loc["PTGS2",C["wt0"]].astype(float).mean()))

# ---------------- GSE281503 hypothalamus ----------------
print("\n"+"="*70)
g=pd.read_csv("geo/gse281503_per_gene.tsv",sep="\t").set_index("feature")
counts=g[[c for c in g.columns if c.endswith("__counts")]].apply(pd.to_numeric,errors="coerce")
counts.columns=[c.replace("__counts","") for c in counts.columns]
geomean=np.exp(np.log(counts.replace(0,np.nan)).mean(axis=1))
sf=counts.div(geomean,axis=0).median(axis=0)  # per-column size factors
norm=counts.div(sf,axis=1); lib=counts.sum(axis=0)
logcpm=np.log2(norm.div(lib,axis=1)*1e6+0.5)
sal=[c for c in logcpm.columns if c.startswith("Saline_Vehi")]
lps=[c for c in logcpm.columns if c.startswith("LPS_Vehi")]
keep=(counts[sal+lps].sum(axis=1)>=10).values
h=de(logcpm.loc[keep], sal, lps)
h["mean_saline_logCPM"]=logcpm.loc[keep][sal].mean(axis=1).values
h["mean_lps_logCPM"]=logcpm.loc[keep][lps].mean(axis=1).values
h.to_csv("results/GSE281503_hypothal_LPS_ownDE.csv",index=False)
mtg=["Ptgs1","Ptgs2","Ptges","Ptger3","Tnf","Il1b","Il6","Nfkb1","Actb","Gapdh","Hprt","Tlr4","Trpv1","Scn10a","Calca"]
sub=h[h.gene.isin(mtg)].copy(); sub["rank"]=sub.index+1; sub["tested"]=len(h)
print(sub[["gene","log2FC","p","fdr","rank","tested","mean_saline_logCPM","mean_lps_logCPM"]].to_string(index=False))
sub.to_csv("results/GSE281503_hypothal_targets.csv",index=False)
edge=g[["edge_fc","edge_p","edge_fdr"]].apply(pd.to_numeric,errors="coerce")
edge=edge.loc[edge.index.intersection(mtg)]
print("\nDeposited EDGE stats (Saline_Vehi vs LPS_Vehi):\n", edge.to_string())
d=h.sort_values("log2FC",ascending=False).reset_index(drop=True)
for gene in ["Ptgs2","Ptgs1","Il1b","Tnf","Actb","Gapdh"]:
    r=d.index[d.gene==gene][0]+1
    print(f"{gene}: FC rank {r}/{len(d)} (top {100*r/len(d):.2f}%), log2FC={d.loc[r-1,'log2FC']:.3f}, FDR={d.loc[r-1,'fdr']:.2e}")
