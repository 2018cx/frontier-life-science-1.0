import gzip, numpy as np, pandas as pd, json, re
from scipy import stats
from statsmodels.stats.multitest import multipletests
path="/app/analysis/data/GSE26887_series_matrix.txt.gz"
txt=gzip.decompress(open(path,"rb").read()).decode(errors="ignore")
lines=txt.split("\n")
meta={}
start=None
for i,l in enumerate(lines):
    if l.startswith("!Sample_title") or l.startswith("!Sample_source_name_ch1") or l.startswith("!Sample_geo_accession"):
        k,v=l.split("\t",1); meta[k]=[x.strip('"') for x in v.split("\t")]
    if l.startswith("!series_matrix_table_begin"): start=i; break
titles=meta["!Sample_title"]; src=meta["!Sample_source_name_ch1"]; gsm=meta["!Sample_geo_accession"]
groups=[]
for s in src:
    if "CONTROL" in s: groups.append("NF")
    elif "NON DIABETIC" in s: groups.append("HF_NDM")
    elif "DIABETIC" in s: groups.append("HF_DM")
    else: groups.append("?")
print("group counts:", pd.Series(groups).value_counts().to_dict())
hdr_row = [x.strip('"') for x in lines[start+1].split("\t")]
tbl=[]
for l in lines[start+2:]:
    if l.startswith("!series_matrix_table_end"): break
    if not l.strip(): continue
    p=l.split("\t")
    tbl.append([p[0].strip('"')]+[float(x) if x not in ('""','NA','') else np.nan for x in p[1:]])
cols=hdr_row
print("matrix header:", cols[:4], "n cols:", len(cols))
df=pd.DataFrame(tbl, columns=cols).set_index("ID_REF")
print("expression matrix:", df.shape)
X=df[gsm]
# annotation
ann = pd.read_csv("/app/analysis/data/GPL6244.annot.gz", sep="\t", skiprows=27, low_memory=False)
ann = ann.dropna(subset=["Gene symbol"])
ann["ID"]=ann["ID"].astype(str)
sym2probe = {}
for _,r in ann.iterrows():
    for s in str(r["Gene symbol"]).split("///"):
        sym2probe.setdefault(s.strip(), []).append(str(r["ID"]))
hf = np.array([g!="NF" for g in groups])
print("n HF:", hf.sum(), "n NF:", (~hf).sum())
res=[]
for probe in X.index:
    v=X.loc[probe].values.astype(float)
    a=v[hf]; b=v[~hf]
    if np.isnan(a).any() or np.isnan(b).any(): continue
    t,p=stats.ttest_ind(a,b,equal_var=False)
    res.append((probe, a.mean(), b.mean(), a.mean()-b.mean(), t, p))
res=pd.DataFrame(res, columns=["probe","mean_HF","mean_NF","diff","t","p"]).set_index("probe")
res["fdr"]=multipletests(res["p"], method="fdr_bh")[1]
print("probes tested:", len(res), "| FDR<0.05:", int((res["fdr"]<0.05).sum()))
for g in ["SLC5A2","SLC5A1","NPPA","MYH7","COL1A1","TNNT2","ACTB","GAPDH"]:
    ps = sym2probe.get(g, [])
    ps = [p for p in ps if p in res.index]
    if not ps:
        # also look for probes that map to the gene in the annotation but not in the matrix
        allp = sym2probe.get(g, [])
        print(f"{g:8s} probes in annotation {allp} -> present in matrix: {[p for p in allp if p in X.index]} | signal values: {[round(float(X.loc[p].mean()),2) for p in allp if p in X.index]}")
        continue
    for p in ps:
        r=res.loc[p]
        print(f"{g:8s} probe {p}: mean_HF={r['mean_HF']:.2f} mean_NF={r['mean_NF']:.2f} diff={r['diff']:+.2f} p={r['p']:.3g} FDR={r['fdr']:.3g}")
res.to_csv("/app/analysis/out/GSE26887_HF_vs_NF.tsv", sep="\t")
json.dump({"groups":{k:int(v) for k,v in pd.Series(groups).value_counts().items()}}, open("/app/analysis/out/GSE26887_summary.json","w"))
