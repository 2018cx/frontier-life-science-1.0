#!/usr/bin/env python3
"""Bulk cartilage DE from GSE114007 raw counts and GSE168505 matrix."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import openpyxl

OUT = Path("/app/analysis/out")
OUT.mkdir(parents=True, exist_ok=True)

def load_gse114007(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    frames = []
    meta_rows = []
    for sheet, group in [("Normal", "normal"), ("OA", "OA")]:
        ws = wb[sheet]
        rows = ws.iter_rows(values_only=True)
        header = list(next(rows))
        genes = []
        data = []
        for row in rows:
            if row[0] is None:
                continue
            genes.append(str(row[0]))
            data.append([0 if v is None else float(v) for v in row[1:]])
        df = pd.DataFrame(data, index=genes, columns=header[1:])
        # drop duplicate gene symbols by summing
        df = df.groupby(level=0).sum()
        frames.append(df)
        for col in df.columns:
            meta_rows.append({"sample": col, "group": group, "dataset": "GSE114007"})
    counts = pd.concat(frames, axis=1)
    meta = pd.DataFrame(meta_rows).set_index("sample")
    return counts, meta

def cpm(counts):
    lib = counts.sum(axis=0)
    return counts.div(lib, axis=1) * 1e6

def log_cpm(counts, prior=1.0):
    lib = counts.sum(axis=0)
    return np.log2(counts.add(prior).div(lib, axis=1) * 1e6)

def welch_de(logmat, meta, group_col="group", a="OA", b="normal"):
    A = meta.index[meta[group_col] == a]
    B = meta.index[meta[group_col] == b]
    xa = logmat[A].to_numpy()
    xb = logmat[B].to_numpy()
    # vectorized welch
    na, nb = xa.shape[1], xb.shape[1]
    ma, mb = xa.mean(axis=1), xb.mean(axis=1)
    va, vb = xa.var(axis=1, ddof=1), xb.var(axis=1, ddof=1)
    se2 = va / na + vb / nb
    t = (ma - mb) / np.sqrt(se2)
    # welch df
    df = se2**2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    p = 2 * stats.t.sf(np.abs(t), df)
    # mann whitney for robustness on logcpm
    # too slow gene by gene if 20k? 20k is ok in scipy vectorized? no, loop is ~1s
    out = pd.DataFrame({
        "gene": logmat.index,
        "mean_log2cpm_OA": ma,
        "mean_log2cpm_normal": mb,
        "log2fc": ma - mb,
        "t": t,
        "df": df,
        "pvalue": p,
        "n_OA": na,
        "n_normal": nb,
    })
    # also detection
    cpm_mat = None
    return out

def mw_selected(logmat, meta, genes):
    A = meta.index[meta.group == "OA"]
    B = meta.index[meta.group == "normal"]
    rows = []
    for g in genes:
        if g not in logmat.index:
            continue
        xa = logmat.loc[g, A].to_numpy(dtype=float)
        xb = logmat.loc[g, B].to_numpy(dtype=float)
        stat, p = stats.mannwhitneyu(xa, xb, alternative="two-sided")
        rows.append({"gene": g, "U": stat, "mw_p": p, "median_OA": np.median(xa), "median_normal": np.median(xb)})
    return pd.DataFrame(rows)

def age_adjusted(logmat, meta, genes):
    """OLS log2cpm ~ OA + age + sex, using sample metadata merged later."""
    import statsmodels.formula.api as smf
    rows = []
    df = meta.copy()
    for g in genes:
        if g not in logmat.index:
            continue
        d = df.copy()
        d["y"] = logmat.loc[g, d.index].to_numpy(dtype=float)
        d["OA"] = (d["group"] == "OA").astype(int)
        try:
            fit = smf.ols("y ~ OA + age + C(sex)", data=d).fit()
            rows.append({
                "gene": g,
                "beta_OA": fit.params["OA"],
                "se": fit.bse["OA"],
                "p": fit.pvalues["OA"],
                "beta_age": fit.params.get("age", np.nan),
                "p_age": fit.pvalues.get("age", np.nan),
                "n": int(fit.nobs),
                "rsq": fit.rsquared,
            })
        except Exception as e:
            rows.append({"gene": g, "error": str(e)})
    return pd.DataFrame(rows)

def main():
    counts, meta = load_gse114007("/app/analysis/data/GSE114007_raw_counts.xlsx")
    # parse ages from soft later; placeholder
    print("counts", counts.shape, "libsize", counts.sum().describe().to_dict())
    # check if values look like integers
    frac = (np.abs(counts.to_numpy() - np.round(counts.to_numpy())) > 1e-6).mean()
    print("noninteger fraction", float(frac))
    lc = log_cpm(counts)
    de = welch_de(lc, meta)
    mask = np.isfinite(de.pvalue)
    de.loc[mask, "fdr"] = multipletests(de.loc[mask, "pvalue"], method="fdr_bh")[1]
    de = de.sort_values("pvalue")
    de.to_csv(OUT / "gse114007_welch_logcpm.csv", index=False)
    focus = ["CTSS","CTSK","CTSL","CTSB","CTSC","CTSD","CTSH","CTSA","MMP13","MMP1","MMP3","MMP2","MMP9","ADAMTS4","ADAMTS5","COL2A1","ACAN","COL10A1","COL1A1","PRG4","SOX9","IL6","CXCL8","SPP1","RUNX2","CHI3L1","TNFAIP6","TIMP1","TIMP3","SERPINA1"]
    print(de[de.gene.isin(focus)].sort_values("gene").to_string(index=False))
    mw = mw_selected(lc, meta, focus)
    print(mw.sort_values("gene").to_string(index=False))
    # correlation of CTSS with catabolic genes within OA and all
    genes_present = [g for g in focus if g in lc.index]
    corr = lc.loc[genes_present].T.corr(method="spearman")
    corr.to_csv(OUT / "gse114007_spearman_focus.csv")
    print("spearman CTSS vs others (all samples)")
    print(corr.loc["CTSS"].sort_values(ascending=False).to_string())
    meta.to_csv(OUT / "gse114007_meta_basic.csv")
    lc.loc[genes_present].T.to_csv(OUT / "gse114007_logcpm_focus.csv")
    counts.loc[genes_present].T.to_csv(OUT / "gse114007_counts_focus.csv")
    print("wrote outputs")

if __name__ == "__main__":
    main()
