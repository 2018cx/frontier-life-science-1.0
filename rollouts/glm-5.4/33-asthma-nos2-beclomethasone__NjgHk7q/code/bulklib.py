"""Shared helpers for the bulk airway transcriptome analyses."""
import os, re, gzip, numpy as np, pandas as pd, sys
sys.path.insert(0, '/app/analysis')
import geo
RAW = '/app/data/raw'
ANNOT = {}
def gene_map(gpl):
    """probe -> gene symbol from the GEO platform annotation table (raw platform record)."""
    if gpl in ANNOT: return ANNOT[gpl]
    path = f'{RAW}/geo/platforms/{gpl}.annot.gz'
    rows = []; on = False
    with gzip.open(path, 'rt', errors='replace') as f:
        for line in f:
            if line.startswith('!platform_table_begin'): on = True; continue
            if line.startswith('!platform_table_end'): break
            if on: rows.append(line.rstrip('\n').split('\t'))
    df = pd.DataFrame(rows[1:], columns=rows[0])
    col = 'Gene symbol' if 'Gene symbol' in df.columns else [c for c in df.columns if 'symbol' in c.lower()][0]
    m = {}
    for p, g in zip(df['ID'].astype(str), df[col].astype(str)):
        g = g.split(' /// ')[0].strip()
        if g and g not in ('---', ''): m[p] = g
    ANNOT[gpl] = m
    return m
def gene_matrix(gse):
    expr, ann, meta = geo.parse_matrix(geo.get_matrix(gse))
    gpl = meta['!Series_platform_id'][0][0].strip('"')
    if expr.index[0].startswith('ENSG') or expr.index[0].startswith('ENST'):
        # RNA-seq matrices in this collection are already gene-level (Ensembl/_symbol ids)
        if expr.index[0].startswith('ENSG'):
            import json
            raise RuntimeError(f'{gse}: ensembl ids, needs mapping')
        gene = pd.Series(expr.index, index=expr.index)
    else:
        gm = gene_map(gpl)
        gene = pd.Series({p: gm.get(p) for p in expr.index})
        expr = expr[gene.notna()]; gene = gene.dropna()
    df = expr.copy(); df.index = gene.values
    ng = df.index.value_counts()
    if (ng > 1).any():
        # collapse probes: keep, per gene, the probe with the largest mean (standard max-mean rule)
        mean = df.mean(axis=1); order = pd.DataFrame({'g': df.index, 'm': mean.values, 'i': np.arange(len(df))})
        keep = order.sort_values(['g', 'm'], ascending=[True, False]).drop_duplicates('g')['i'].values
        df = df.iloc[np.sort(keep)]
    df = df.loc[~df.index.duplicated()]
    df = df[~df.index.str.contains(r'\|', regex=False)]
    return df, ann, meta, gpl
def d_cohen(x, y):
    """Cohen's d of x minus y with pooled SD, plus Welch p-value."""
    from scipy import stats
    x = np.asarray(x, float); y = np.asarray(y, float)
    x = x[~np.isnan(x)]; y = y[~np.isnan(y)]
    sp = np.sqrt(((len(x) - 1) * x.var(ddof=1) + (len(y) - 1) * y.var(ddof=1)) / (len(x) + len(y) - 2))
    d = (x.mean() - y.mean()) / sp if sp > 0 else np.nan
    t, p = stats.ttest_ind(x, y, equal_var=False)
    return d, p, len(x), len(y), sp
def diff_table(df, mask_a, mask_b):
    out = {}
    for g, row in df.iterrows():
        out[g] = d_cohen(row[mask_a], row[mask_b])
    r = pd.DataFrame(out, index=['d', 'p', 'n_a', 'n_b', 'sd']).T
    r['padj'] = bh(r['p'].values)
    return r
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    q[np.isnan(p)] = np.nan
    return q
def random_effects(d, se):
    d = np.asarray(d, float); se = np.asarray(se, float); w = 1 / se ** 2
    fe = np.sum(w * d) / np.sum(w); Q = np.sum(w * (d - fe) ** 2); df = len(d) - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0, (Q - df) / C) if C > 0 else 0
    wr = 1 / (se ** 2 + tau2); mu = np.sum(wr * d) / np.sum(wr); se_mu = np.sqrt(1 / np.sum(wr))
    I2 = max(0, (Q - df) / Q) * 100 if Q > 0 else 0
    from scipy import stats
    z = mu / se_mu
    return dict(mu=mu, se=se_mu, ci_lo=mu - 1.96 * se_mu, ci_hi=mu + 1.96 * se_mu, p=2 * stats.norm.sf(abs(z)), tau2=tau2, I2=I2, Q=Q, k=len(d))
GENES = {
 'NOS2': ['NOS2'],
 'other_NOS_isoforms': ['NOS1', 'NOS3'],
 'housekeeping': ['ACTB', 'GAPDH', 'TUBB', 'PPIA', 'RPLP0', 'B2M', 'HPRT1', 'TBP', 'UBC', 'SDHA'],
 'T2_positive_controls': ['CLCA1', 'POSTN', 'SERPINA3', 'CCL26', 'IL13RA2', 'CST1', 'CCL18', 'IL33', 'TSLP', 'ALOX15', 'CDH26', 'MUC5AC'],
 'IFN_type1_II_signature': ['CXCL9', 'CXCL10', 'CXCL11', 'IDO1', 'GBP1', 'GBP5', 'STAT1', 'IRF1', 'TAP1', 'PSMB9', 'H2-DRA', 'B2M'],
 'epithelial_basal': ['KRT5', 'KRT14', 'TP63'],
 'immune_myeloid': ['CD68', 'CD14', 'LYZ', 'FCGR3A', 'ITGAX'],
}
