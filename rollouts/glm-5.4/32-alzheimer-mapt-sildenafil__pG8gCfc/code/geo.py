"""Helpers for GEO series-matrix parsing, probe->gene mapping and vectorized differential expression."""
import gzip, re, numpy as np, pandas as pd

def read_series_matrix(path):
    """Return (expr DataFrame genes/probes x samples, sample DataFrame)."""
    meta = {}
    table = None
    with gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace") as f:
        header = None; rows = []
        in_table = False
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                in_table = True; continue
            if line.startswith("!series_matrix_table_end"):
                break
            if in_table:
                parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
                if header is None: header = parts
                else: rows.append(parts)
                continue
            if line.startswith("!Sample_"):
                parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
                key = parts[0][1:].replace("Sample_", "", 1) if parts[0].startswith("!Sample_") else parts[0][1:]
                meta.setdefault(key, []).append(parts[1:])
    expr = pd.DataFrame([r[1:] for r in rows], index=[r[0] for r in rows], columns=header[1:], dtype=float)
    sample = pd.DataFrame({"geo_accession": header[1:]}, index=header[1:])
    for key, blocks in meta.items():
        for i, vals in enumerate(blocks):
            if key == "characteristics_ch1":
                # split "field: value" into columns
                fields = [v.split(":", 1)[0].strip().lower().replace(" ", "_") if ":" in v else "char%d" % i for v in vals]
                for fld in sorted(set(fields)):
                    col = "ch_" + fld
                    if col in sample: col += "_%d" % i
                    sample[col] = [v.split(":", 1)[1].strip() if ":" in v else v for v in vals]
            else:
                sample[key + ("" if len(blocks) == 1 else "_%d" % i)] = vals
    return expr, sample

def load_platform_annot(path):
    """GEO annot.gz -> DataFrame with columns ID, Gene symbol, Gene title."""
    rows = []; header = None
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!") or line.startswith("#") or line.startswith("^") or line.startswith("!platform_table_begin"):
                continue
            if line.startswith("!platform_table_end"): break
            parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
            if header is None: header = parts; continue
            rows.append(parts)
    df = pd.DataFrame(rows, columns=header)
    return df

def probes_to_genes(expr, annot, id_col="ID", sym_col="Gene symbol"):
    m = annot[[id_col, sym_col]].dropna()
    m = m[~m[sym_col].isin(["", "---"])]
    m["ID"] = m[id_col].astype(str)
    e = expr.copy(); e.index = e.index.astype(str)
    e = e[e.index.isin(set(m["ID"]))]
    merged = m.merge(e.reset_index().rename(columns={"index": "ID"}), on="ID")
    merged[sym_col] = merged[sym_col].str.split("///").str[0].str.strip()
    # collapse: keep the probe with the highest mean expression per gene
    merged["__mean"] = merged.drop(columns=["ID", sym_col]).mean(axis=1)
    merged = merged.sort_values("__mean", ascending=False).drop_duplicates(sym_col)
    out = merged.drop(columns=["ID", "__mean"]).set_index(sym_col)
    return out

def fit_genes(Y, X, clusters=None):
    """Vectorized OLS for many genes. Y: samples x genes (numpy). X: samples x p (numpy, with intercept).
    Returns dict of arrays: beta (p x g), se (p x g), t (p x g). Cluster-robust SE if clusters given."""
    n, g = Y.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = XtX_inv @ (X.T @ Y)
    E = Y - X @ B
    p = X.shape[1]
    if clusters is None:
        sigma2 = (E ** 2).sum(0) / (n - p)
        se = np.sqrt(np.outer(np.diag(XtX_inv), sigma2))
    else:
        cl = pd.Series(clusters).values
        meat = np.zeros((p, p, g))
        for c in np.unique(cl):
            idx = cl == c
            S = X[idx].T @ E[idx]  # p x g
            meat += np.einsum("ig,jg->ijg", S, S)
        G = len(np.unique(cl))
        adj = (G / (G - 1)) * ((n - 1) / (n - p))
        var = np.einsum("ip,pqg,qj->ijg", XtX_inv, meat, XtX_inv) * adj
        se = np.sqrt(np.stack([np.diag(var[:, :, k]) for k in range(g)], axis=1))  # p x g
    t = B / se
    return {"beta": B, "se": se, "t": t, "n": n}

def design(df, terms, categorical=()):
    """Build design matrix from sample df: intercept + each term (categorical one-hot with drop-first)."""
    cols = [np.ones(len(df))]; names = ["intercept"]
    for t in terms:
        if t in categorical:
            dummies = pd.get_dummies(df[t].astype(str), drop_first=True)
            for c in dummies.columns:
                cols.append(dummies[c].values.astype(float)); names.append(f"{t}={c}")
        else:
            v = pd.to_numeric(df[t], errors="coerce").values.astype(float)
            m = np.nanmean(v)
            v = np.nan_to_num(v, nan=0.0 if np.isnan(m) else m)
            cols.append(v); names.append(t)
    return np.column_stack(cols), names
