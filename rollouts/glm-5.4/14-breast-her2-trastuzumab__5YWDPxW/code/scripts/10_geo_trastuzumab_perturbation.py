import gzip,glob,os,re,json
import numpy as np,pandas as pd
from scipy import stats
D="/app/data/raw/geo/GSE141352"; OUT="/app/analysis/tables"
cols={}
for f in sorted(glob.glob(D+"/*.txt.gz")):
    gsm=os.path.basename(f).split("_")[0]
    df=pd.read_csv(f,sep="\t",index_col=0)
    cols[gsm]=df["Counts"]
X=pd.DataFrame(cols)
titles={}
for block in open("/app/data/raw/geo/GSE141352.gsm.txt").read().split("^SAMPLE = ")[1:]:
    t=re.search(r"!Sample_title = (.+)",block).group(1).strip(); g=re.search(r"!Sample_geo_accession = (.+)",block).group(1).strip()
    titles[g]=t
t2g=titles
X=X.rename(columns=t2g)
meta=pd.DataFrame([re.match(r"(.+?)_(\d+h)_(.+)_(\d)$",c).groups() for c in X.columns],columns=["line","time","treat","rep"],index=X.columns)
print(X.shape); print(meta.groupby(["line","time","treat"]).size().unstack(fill_value=0))
lib=X.sum(); cpm=X/lib*1e6; L=np.log2(cpm+1)
keep=(cpm>1).sum(axis=1)>=3; L=L[keep]; cpm=cpm[keep]; print("expressed genes",keep.sum())
ERBB2="ENSG00000141736"; ERBB3="ENSG00000111985"; EGFR="ENSG00000146648"
rows=[]
for line in meta.line.unique():
    s=meta.index[(meta.line==line)&(meta.treat=="unb")]
    rows.append((line,cpm.loc[ERBB2,s].mean(),L.loc[ERBB2,s].mean(),cpm.loc[EGFR,s].mean(),cpm.loc["ENSG00000075624",s].mean()))
e=pd.DataFrame(rows,columns=["line","ERBB2_cpm","ERBB2_log2cpm","EGFR_cpm","ACTB_cpm"]); print(e); e.to_csv(OUT+"/geo_erbb2_per_line.csv",index=False)
# rank of ERBB2 among genes in N87
def de(a,b):  # a treated, b untreated index lists
    A=L[a].values; B=L[b].values
    lfc=A.mean(1)-B.mean(1)
    t,p=stats.ttest_ind(A,B,axis=1,equal_var=False)
    from statsmodels.stats.multitest import multipletests
    q=multipletests(p,method="fdr_bh")[1]
    return pd.DataFrame({"lfc":lfc,"p":p,"q":q},index=L.index)
res={}
for line in meta.line.unique():
    for time in meta.time.unique():
        for tr in ["Tra","Afa","Tra+Afa","Cet","EGF"]:
            a=meta.index[(meta.line==line)&(meta.time==time)&(meta.treat==tr)]; b=meta.index[(meta.line==line)&(meta.time==time)&(meta.treat=="unb")]
            if len(a)<3 or len(b)<3: continue
            r=de(a,b); res[(line,time,tr)]=r
summ=[]
for k,r in res.items():
    summ.append((*k,int(((r.q<0.05)&(r.lfc.abs()>0.5)).sum()),int(((r.q<0.05)&(r.lfc>0.5)).sum()),int(((r.q<0.05)&(r.lfc<-0.5)).sum()),float(r.lfc.abs().mean()),float((r.p<0.01).mean())))
S=pd.DataFrame(summ,columns=["line","time","treat","nDE_q05_lfc05","nUp","nDown","mean_abs_lfc","frac_p<0.01"]); print(S); S.to_csv(OUT+"/geo_de_summary.csv",index=False)
# overlap of Tra and Afa response in each line/time
ov=[]
for line in meta.line.unique():
    for time in meta.time.unique():
        if (line,time,"Tra") in res and (line,time,"Afa") in res:
            t=res[(line,time,"Tra")]; a=res[(line,time,"Afa")]
            sig=lambda r:set(r.index[(r.q<0.1)&(r.lfc.abs()>0.5)])
            st,sa=sig(t),sig(a)
            ov.append((line,time,len(st),len(sa),len(st&sa),float(stats.pearsonr(t.lfc,a.lfc)[0]) if len(st)>1 else np.nan))
O=pd.DataFrame(ov,columns=["line","time","nTra","nAfa","overlap","pearson_lfc_all_genes_Tra_vs_Afa"]); print(O); O.to_csv(OUT+"/geo_tra_afa_overlap.csv",index=False)
pd.to_pickle({"res":res,"meta":meta,"L":L,"cpm":cpm},OUT+"/geo_gse141352.pkl")
