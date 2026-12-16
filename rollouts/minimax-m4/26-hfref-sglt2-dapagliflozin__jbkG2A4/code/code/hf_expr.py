import sys; sys.path.insert(0,'/app/analysis/code')
from fetch2 import get
import gzip, numpy as np, pandas as pd, json
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

# --- metadata from GEO series matrix
u="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE116nnn/GSE116250/matrix/GSE116250_series_matrix.txt.gz"
r=get(u, tries=3, timeout=90)
txt=gzip.decompress(r.content).decode(errors="ignore")
meta={}
for line in txt.split("\n"):
    if line.startswith("!Sample_title") or line.startswith("!Sample_characteristics_ch1") or line.startswith("!Sample_geo_accession"):
        k, v = line.split("\t",1)
        meta.setdefault(k,[]).append([x.strip('"') for x in v.strip().split("\t")])
titles = meta["!Sample_title"][0]
chars = meta["!Sample_characteristics_ch1"]
rows=[]
for i,t in enumerate(titles):
    d={"sample":t}
    for c in chars:
        kk = c[i]
        if ":" in kk:
            k,v = kk.split(":",1); d[k.strip()]=v.strip()
    rows.append(d)
md = pd.DataFrame(rows)
print(md.head(3).to_string())
md["group"] = md["disease"].map({"non-failing":"NF","dilated cardiomyopathy":"DCM","ischemic cardiomyopathy":"ICM"})
print(md["group"].value_counts().to_dict())
md["age"] = pd.to_numeric(md.get("age"), errors="coerce")
md["sex"] = md.get("Sex")
md.to_csv("/app/analysis/data/GSE116250_metadata.tsv", sep="\t", index=False)

# --- expression
df = pd.read_csv("/app/analysis/data/GSE116250_rpkm.txt.gz", sep="\t")
samples0 = [c for c in df.columns if c not in ("Gene","Common_name")]
df["_mean"] = df[samples0].astype(float).mean(axis=1)
df = df.sort_values("_mean", ascending=False).drop_duplicates("Gene").drop(columns=["_mean"])
df = df.set_index("Gene")
samples = [c for c in df.columns if c!="Common_name"]
print("expression matrix:", df.shape, "samples:", len(samples))
X = np.log2(df[samples].astype(float)+1.0)
X = X.loc[(X>0).sum(axis=1) >= 5]     # keep genes expressed in >=5 samples
print("genes after filter (log2(RPKM+1)>0 in >=5 samples):", X.shape[0])

grp = md.set_index("sample").loc[samples, "group"]
def de(a, b, covars=True):
    """linear model log2expr ~ group + age + sex, contrast a vs b"""
    y = X.loc[:, grp.isin([a,b])]
    g = (grp[grp.isin([a,b])]==a).astype(int)
    age = md.set_index("sample").loc[y.columns,"age"].astype(float)
    sex = (md.set_index("sample").loc[y.columns,"sex"]=="Male").astype(int)
    D = pd.DataFrame({"g":g.values}, index=y.columns)
    if covars:
        D["age"]=age.values; D["sex"]=sex.values
    D = sm.add_constant(D)
    res=[]
    Dm = D.astype(float).values
    for gene in y.index:
        v = y.loc[gene].values
        m = sm.OLS(v, Dm).fit()
        res.append((gene, m.params[1], m.bse[1], m.pvalues[1], m.tvalues[1]))
    return pd.DataFrame(res, columns=["gene","log2FC","se","p","t"]).set_index("gene")
out={}
for name,(a,b) in {"HFrEF_DCM+ICM_vs_NF":("DCM","NF"), "HFrEF_DCM_vs_NF":("DCM","NF"), "ICM_vs_NF":("ICM","NF")}.items():
    pass
res_all = de("DCM","NF")
res_all["fdr"] = multipletests(res_all["p"].fillna(1), method="fdr_bh")[1]
res_icm = de("ICM","NF"); res_icm["fdr"] = multipletests(res_icm["p"].fillna(1), method="fdr_bh")[1]
# combined HFrEF (DCM+ICM) vs NF
grp2 = grp.replace({"DCM":"HF","ICM":"HF"})
def de2():
    y = X
    g = (grp2=="HF").astype(int)
    D = pd.DataFrame({"g":g.values}, index=y.columns)
    D["age"]=md.set_index("sample").loc[y.columns,"age"].astype(float).values
    D["sex"]=(md.set_index("sample").loc[y.columns,"sex"]=="Male").astype(int).values
    D = sm.add_constant(D)
    res=[]
    Dm = D.astype(float).values
    for gene in y.index:
        v=y.loc[gene].values
        m=sm.OLS(v, Dm).fit()
        res.append((gene, m.params[1], m.bse[1], m.pvalues[1]))
    return pd.DataFrame(res, columns=["gene","log2FC","se","p"]).set_index("gene")
res_hf = de2(); res_hf["fdr"]=multipletests(res_hf["p"].fillna(1), method="fdr_bh")[1]
names = df["Common_name"]
for nm in ["SLC5A2","SLC5A1","NPPA","MYH7","ANKRD1","COL1A1","TNNT2","ACTB","GAPDH","SLC9A1"]:
    e = df.index[df["Common_name"]==nm]
    if len(e)==0: print(nm,"not in file"); continue
    g=e[0]
    if g not in X.index:
        print(f"{nm:8s} FILTERED OUT (not expressed in >=5 samples)  max log2(RPKM+1) = {X.loc[g].max() if g in X.index else float(np.log2(df.loc[g,samples].max()+1)):.3f}")
        continue
    v = X.loc[g]
    print(f"{nm:8s} mean log2(RPKM+1) NF={v[grp=='NF'].mean():.2f} DCM={v[grp=='DCM'].mean():.2f} ICM={v[grp=='ICM'].mean():.2f} | "
          f"HFrEF vs NF: log2FC={res_hf.loc[g,'log2FC']:+.3f} p={res_hf.loc[g,'p']:.3g} FDR={res_hf.loc[g,'fdr']:.3g} | "
          f"DCM vs NF: log2FC={res_all.loc[g,'log2FC']:+.3f} p={res_all.loc[g,'p']:.3g}")
    out[nm] = dict(mean_NF=float(v[grp=='NF'].mean()), mean_DCM=float(v[grp=='DCM'].mean()), mean_ICM=float(v[grp=='ICM'].mean()),
                   log2FC_HFrEF=float(res_hf.loc[g,'log2FC']), p=float(res_hf.loc[g,'p']), fdr=float(res_hf.loc[g,'fdr']),
                   raw_RPKM_max=float(df.loc[g,samples].max()))
print("\nnumber of genes with FDR<0.05 (HFrEF vs NF):", int((res_hf["fdr"]<0.05).sum()), "of", len(res_hf))
print("top 10 by p:")
print(res_hf.sort_values("p").head(10).join(names).to_string())
# SLC5A2 raw RPKM distribution
g = df.index[df["Common_name"]=="SLC5A2"][0]
raw = df.loc[g, samples].astype(float)
print("\nSLC5A2 raw RPKM: max=%.4f mean=%.5f  n samples with RPKM>0: %d/%d  n with RPKM>1: %d" % (raw.max(), raw.mean(), (raw>0).sum(), len(raw), (raw>1).sum()))
print("by group:", {k: [round(float(raw[grp==k].max()),4), int((raw[grp==k]>0).sum()), int((grp==k).sum())] for k in ["NF","DCM","ICM"]})
res_hf.to_csv("/app/analysis/out/GSE116250_HFrEF_vs_NF_lm.tsv", sep="\t")
json.dump(out, open("/app/analysis/out/GSE116250_keygenes.json","w"), indent=1)
