import gzip, re, pandas as pd, numpy as np
from scipy import stats
rows={}
with gzip.open("data/geo/GSE157103_series_matrix.txt.gz","rt") as fh:
    for l in fh:
        if l.startswith(("!Sample_title","!Sample_characteristics_ch1")):
            key=l.split("\t",1)[0]; vals=[v.strip().strip('"') for v in l.split("\t")[1:]]
            rows.setdefault(key,[]).append(vals)
titles=rows["!Sample_title"][0]; char=rows["!Sample_characteristics_ch1"]
labels=[c[0].split(":")[0] for c in char]
li={lab:i for i,lab in enumerate(labels)}
meta=[]
for t in titles:
    m=re.match(r"(NON)?COVID_(\d+)", t)
    prefix=("NC" if m.group(1) else "C")+str(int(m.group(2)))
    meta.append({"col_id":prefix,"title":t,
        "disease":char[li["disease state"]][titles.index(t)].split(": ")[1],
        "icu":char[li["icu"]][titles.index(t)].split(": ")[1],
        "vent":char[li["mechanical ventilation"]][titles.index(t)].split(": ")[1]})
meta=pd.DataFrame(meta).set_index("col_id")
counts=pd.read_csv("data/geo/GSE157103_genes.ec.tsv.gz",sep="\t",index_col=0)
counts=counts[~counts.index.duplicated(keep="first")]
assert set(counts.columns)<=set(meta.index), set(counts.columns)-set(meta.index)
m=meta.loc[counts.columns]
logv=np.log2(counts.div(counts.sum(axis=0),axis=1)*1e6+0.5)

def bh(p):
    p=np.asarray(p,float); out=np.full(len(p),np.nan); ok=~np.isnan(p)
    o=np.argsort(p[ok]); idx=np.where(ok)[0][o]; r=p[idx]
    out[idx]=np.minimum.accumulate((r*len(r)/np.arange(1,len(r)+1))[::-1])[::-1].clip(0,1)
    return out
def compare(mask_a, mask_b, label):
    ga=counts.columns[mask_a.values]; gb=counts.columns[mask_b.values]
    lfc=logv[ga].mean(axis=1)-logv[gb].mean(axis=1)
    p=logv.apply(lambda r: stats.mannwhitneyu(r[ga],r[gb],alternative="two-sided").pvalue,axis=1)
    res=pd.DataFrame({"log2FC":lfc,"p":p.values,"FDR":bh(p.values)},index=logv.index)
    res["pctile_absLFC"]=(res.log2FC.abs().rank(pct=True)*100).round(1)
    res.to_csv(f"results/GSE157103_{label}.tsv",sep="\t")
    return res,len(ga),len(gb)
r1,n1a,n1b=compare(m.disease=="COVID-19", m.disease=="non-COVID-19","covid_vs_control")
covid=m.disease=="COVID-19"
r2,n2a,n2b=compare(covid & (m.icu=="yes"), covid & (m.icu=="no"),"icu_vs_nonicu_covid")
r3,n3a,n3b=compare(covid & (m.vent=="yes"), covid & (m.vent=="no"),"vent_vs_nonvent_covid")
keys=["AAK1","GAK","BMP2K","STK16","ACE2","CLTC","AP2M1","CXCL10","IL6","GAPDH","ACTB"]
for name,r,na,nb in [("COVID vs non-COVID",r1,n1a,n1b),("ICU vs non-ICU",r2,n2a,n2b),("vent vs non-vent",r3,n3a,n3b)]:
    print(f"\n== {name} (n={na} vs {nb})")
    print(r.loc[[g for g in keys if g in r.index]].round(3).to_string())
print("\ngenome-wide FDR<0.05 counts:",
      (r1.FDR<0.05).sum(), (r2.FDR<0.05).sum(), (r3.FDR<0.05).sum())
