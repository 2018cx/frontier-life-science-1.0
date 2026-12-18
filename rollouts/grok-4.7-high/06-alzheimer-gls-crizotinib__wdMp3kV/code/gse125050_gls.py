#!/usr/bin/env python3
"""Cell-type resolved GLS in GSE125050 sorted SFG cells vs Braak score."""
import gzip, io, os, re, tarfile
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats

MATRIX = "/app/data/raw/geo/GSE125050_series_matrix.txt.gz"
TAR = "/app/data/raw/geo/GSE125050/GSE125050_RAW.tar"
GENES = ["GLS","GLS2","GFAP","AQP4","SLC1A2","SLC1A3","GLUL","SNAP25","SLC17A7","C1QA","AIF1","GAPDH","ALDH1L1","VIM"]

def roman_to_num(v):
    v = str(v).strip().upper()
    roman = {"0":0,"I":1,"II":2,"III":3,"IV":4,"V":5,"VI":6}
    if v in roman:
        return float(roman[v])
    m = re.search(r"(\d+)", v)
    return float(m.group(1)) if m else np.nan

def load_meta():
    char_rows=[]; accs=None; titles=None
    with gzip.open(MATRIX,"rt",errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_title\t"):
                titles=[v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_geo_accession\t"):
                accs=[v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1\t"):
                char_rows.append([v.strip().strip('"') for v in line.rstrip("\n").split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                break
    n=len(accs)
    per=[dict() for _ in range(n)]
    for row in char_rows:
        for i,item in enumerate(row):
            if item and ":" in item:
                k,v=item.split(":",1)
                per[i][k.strip().lower()]=v.strip()
    meta=pd.DataFrame(per)
    meta["gsm"]=accs
    meta["title"]=titles
    # sample number from GSM order matches sample{k}.tsv starting at GSM3561843 = sample1
    # verify by sorting gsm
    meta["sample_n"]=meta.gsm.str.replace("GSM","").astype(int)
    base=meta.sample_n.min()
    meta["file_n"]=meta.sample_n - base + 1
    meta["braak"]=meta[[c for c in meta.columns if "braak" in c][0]].map(roman_to_num)
    age_col=[c for c in meta.columns if "age" in c][0]
    def parse_age(x):
        x=str(x)
        if ">90" in x: return 93.0
        m=re.search(r"(\d+)", x)
        return float(m.group(1)) if m else np.nan
    meta["age"]=meta[age_col].map(parse_age)
    sex_col=[c for c in meta.columns if c=="sex" or c.startswith("sex")][0]
    meta["sex_m"]=meta[sex_col].astype(str).str.lower().map(lambda s: 1 if s.startswith("m") else (0 if s.startswith("f") else np.nan))
    ct=[c for c in meta.columns if "cell" in c][0]
    dx=[c for c in meta.columns if "diagn" in c][0]
    meta["cell_type"]=meta[ct].str.lower()
    meta["diagnosis"]=meta[dx]
    pmi_col=[c for c in meta.columns if c=="pmi"][0]
    meta["pmi"]=pd.to_numeric(meta[pmi_col], errors="coerce")
    return meta

def extract_genes(tar_path, meta):
    want=set(GENES)
    rows=[]
    with tarfile.open(tar_path, "r") as tar:
        members=tar.getmembers()
        print("tar members", len(members))
        for m in members:
            bn=os.path.basename(m.name)
            mt=re.search(r"sample(\d+)", bn)
            if not mt:
                continue
            n=int(mt.group(1))
            f=tar.extractfile(m)
            if f is None:
                continue
            raw=f.read()
            try:
                text=gzip.decompress(raw).decode("utf-8","replace")
            except Exception:
                text=raw.decode("utf-8","replace")
            # detect header
            lines=text.splitlines()
            if not lines:
                continue
            header=lines[0].split("\t")
            # find gene symbol column
            # common: gene_id, gene_name or first col ensembl second symbol, or counts named
            # We'll scan for a column that contains GLS exactly
            # Read as dataframe limited
            df=pd.read_csv(io.StringIO(text), sep="\t")
            sym_col=None
            for c in df.columns:
                vals=df[c].astype(str)
                if (vals=="GLS").any() and (vals=="GFAP").any():
                    sym_col=c
                    break
            if sym_col is None:
                # maybe index
                if (df.index.astype(str)=="GLS").any():
                    sym_col=None
                    sub=df.loc[df.index.astype(str).isin(want)]
                else:
                    print("NO SYM", bn, df.columns.tolist()[:12], df.head(2).to_string()[:200])
                    if n==1:
                        print(df.head(3))
                    continue
            else:
                sub=df[df[sym_col].isin(want)]
            # count column: numeric column not the symbol
            num_cols=[c for c in sub.columns if c!=sym_col and pd.api.types.is_numeric_dtype(sub[c])]
            if not num_cols:
                # try coerce
                for c in sub.columns:
                    if c==sym_col: continue
                    coerced=pd.to_numeric(sub[c], errors="coerce")
                    if coerced.notna().mean()>0.8:
                        num_cols.append(c)
                        sub=sub.copy(); sub[c]=coerced
            if not num_cols:
                print("no numeric", bn, sub.columns.tolist()[:15])
                continue
            # prefer column named count/expected/TPM
            pref=None
            for key in ["tpm","fpkm","count","expected","reads"]:
                for c in num_cols:
                    if key in str(c).lower():
                        pref=c; break
                if pref: break
            if pref is None:
                pref=num_cols[-1]
            if n==1:
                print("using symbol", sym_col, "value", pref, "cols", list(sub.columns)[:12])
            for _, r in sub.iterrows():
                g=r[sym_col] if sym_col else r.name
                rows.append((n, g, float(r[pref])))
    return pd.DataFrame(rows, columns=["file_n","gene","value"])

def analyze(meta, expr):
    df=expr.merge(meta, on="file_n", how="left")
    print("merged", len(df), "cell types", df.cell_type.value_counts().to_dict())
    print("braak by cell", df.drop_duplicates("file_n").groupby("cell_type").braak.describe())
    df.to_csv("/app/analysis/tables/GSE125050_gene_values.csv", index=False)
    out=[]
    for cell, cdf in df.groupby("cell_type"):
        # one row per sample per gene
        for gene in GENES:
            g=cdf[cdf.gene==gene].copy()
            if g.empty:
                continue
            g=g.dropna(subset=["value","braak"])
            # library-size not available; use log2(value+1)
            g["y"]=np.log2(g.value.clip(lower=0)+1)
            if len(g)<6 or g.braak.nunique()<2:
                print(cell, gene, "n", len(g), "skip")
                continue
            rho,ps=stats.spearmanr(g.y, g.braak)
            cov=["braak"]
            X=g[["braak"]].copy()
            if g.age.notna().sum()>=6 and g.age.nunique()>1:
                X["age"]=g.age
            if g.sex_m.notna().sum()>=6 and g.sex_m.nunique()>1:
                X["sex_m"]=g.sex_m
            if g.pmi.notna().sum()>=6 and g.pmi.nunique()>1:
                X["pmi"]=g.pmi
            use=pd.concat([g.y.reset_index(drop=True), X.reset_index(drop=True)], axis=1).dropna()
            y=use.iloc[:,0]
            XX=sm.add_constant(use.iloc[:,1:].astype(float))
            fit=sm.OLS(y, XX).fit().get_robustcov_results(cov_type="HC3")
            i=list(XX.columns).index("braak")
            rec=dict(cell=cell, gene=gene, n=len(use), rho=float(rho), p_rho=float(ps),
                     beta=float(fit.params[i]), se=float(fit.bse[i]), p=float(fit.pvalues[i]),
                     lo=float(fit.conf_int()[i,0]), hi=float(fit.conf_int()[i,1]),
                     mean=float(g.value.mean()))
            out.append(rec)
            print(f"{cell:12} {gene:8} n={rec['n']:3} rho={rec['rho']:.3f} p_rho={rec['p_rho']:.3g} beta={rec['beta']:.3f} p={rec['p']:.3g} CI=({rec['lo']:.3f},{rec['hi']:.3f}) mean={rec['mean']:.2f}")
    res=pd.DataFrame(out)
    res.to_csv("/app/analysis/tables/GSE125050_assoc.csv", index=False)
    return res

if __name__=="__main__":
    meta=load_meta()
    meta.to_csv("/app/analysis/tables/GSE125050_meta.csv", index=False)
    print(meta.groupby(["cell_type","diagnosis"]).size())
    print("braak range", meta.braak.min(), meta.braak.max(), "n", len(meta))
    expr=extract_genes(TAR, meta)
    print(expr.head())
    analyze(meta, expr)
