"""Utilities: parse GEO series matrices into expression + sample metadata; probe->gene maps."""
import gzip, collections
import numpy as np
import pandas as pd


def read_series_matrix(path):
    samples, chars, rows, names = [], collections.defaultdict(dict), [], []
    intab = False
    with gzip.open(path, "rt", errors="replace") as h:
        for line in h:
            if line.startswith("!Sample_geo_accession"):
                samples = [s.strip('"') for s in line.rstrip("\n").split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [s.strip('"') for s in line.rstrip("\n").split("\t")[1:]]
                chars["title"] = dict(zip(samples, titles))
            elif line.startswith("!Sample_characteristics_ch1"):
                vals = [s.strip('"') for s in line.rstrip("\n").split("\t")[1:]]
                for s, v in zip(samples, vals):
                    if ":" in v:
                        k, x = v.split(":", 1)
                        chars[k.strip().lower()][s] = x.strip()
            elif line.startswith("!series_matrix_table_begin"):
                intab = True
                hdr = h.readline()
                assert [s.strip('"') for s in hdr.rstrip("\n").split("\t")[1:]] == samples
            elif intab:
                if line.startswith("!series_matrix_table_end"):
                    break
                p = line.rstrip("\n").split("\t")
                names.append(p[0].strip('"'))
                rows.append(p[1:])
    X = np.array(rows, dtype=float)
    expr = pd.DataFrame(X, index=names, columns=samples)
    meta = pd.DataFrame({k: pd.Series(v) for k, v in chars.items()}).reindex(samples)
    return expr, meta


def soft_platform_map(path, cols=("ID", "GENE_SYMBOL", "ENTREZ_GENE_ID")):
    """Parse a GPLxxx_family.soft.gz platform table into a DataFrame."""
    out, header = [], None
    with gzip.open(path, "rt", errors="replace") as h:
        started = False
        for line in h:
            if line.startswith("!platform_table_begin"):
                started = True
                continue
            if line.startswith("!platform_table_end"):
                break
            if started:
                f = line.rstrip("\n").split("\t")
                if header is None:
                    header = f
                else:
                    out.append(f)
    df = pd.DataFrame(out, columns=header)
    return df[[c for c in cols if c in df.columns]]


def annot_map(path):
    """GEO '.annot.gz' platform annotation: skip the preamble, read the tabular part."""
    with gzip.open(path, "rt", errors="replace") as h:
        lines = h.readlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("ID\t"))
    import io
    df = pd.read_csv(io.StringIO("".join(lines[i:])), sep="\t", low_memory=False)
    return df[["ID", "Gene symbol", "Gene ID"]].rename(columns={"Gene symbol": "GENE_SYMBOL", "Gene ID": "ENTREZ_GENE_ID"})


def collapse_to_genes(expr, probe_map, min_mean=None):
    """One probe per gene: the probe with the highest mean expression. Returns (gene expr, n_probes per gene)."""
    pm = probe_map.copy()
    pm["probe"] = pm["ID"].astype(str)
    pm = pm.dropna(subset=["GENE_SYMBOL"])
    pm = pm[pm["GENE_SYMBOL"].astype(str).str.len() > 0]
    sym = pm.set_index("probe")["GENE_SYMBOL"].astype(str)
    sym = sym[~sym.index.duplicated()]
    e = expr.loc[expr.index.intersection(sym.index)]
    g = sym.reindex(e.index).str.split("///").str[0].str.strip()
    mean_e = e.mean(axis=1)
    df = pd.DataFrame({"gene": g.values, "mean": mean_e.values}, index=e.index)
    df = df.sort_values("mean", ascending=False)
    df = df[~df["gene"].duplicated()]
    out = e.loc[df.index]
    out.index = df["gene"].values
    nprobes = g.value_counts()
    return out, nprobes


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def ols_full(X, Y):
    """OLS for many responses. X (n x k) with intercept, Y (n x g). Returns beta, se, t, p, df."""
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = XtX_inv @ X.T @ Y
    R = Y - X @ B
    df = n - k
    s2 = (R ** 2).sum(0) / df
    se = np.sqrt(np.outer(np.diag(XtX_inv), s2))
    t = B / se
    from scipy import stats
    p = 2 * stats.t.sf(np.abs(t), df)
    return B, se, t, p, df
