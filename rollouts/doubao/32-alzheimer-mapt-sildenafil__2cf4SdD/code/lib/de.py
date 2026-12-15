import sys, os
sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
from geoutil import read_series_matrix, characteristics_dict, log2_if_needed

NEURONAL = ['RBFOX3','SNAP25','SYT1','SLC17A7','GAD1','TUBB3','SYN1']
GLIAL = ['GFAP','AIF1','TREM2','TYROBP','C1QA','MBP','AQP4']
AD_AXIS = ['APP','APOE','PSEN1','BACE1','CLU','SORL1']
FOCUS = ['MAPT'] + NEURONAL + GLIAL + AD_AXIS

def load_biomart_map(path):
    df = pd.read_csv(path, sep='\t', dtype=str).dropna(how='all')
    df.columns = ['probe','symbol','entrez']
    df = df[df['symbol'].notna() & (df['symbol'].str.strip()!='')]
    return df.groupby('probe')['symbol'].apply(lambda v: sorted(set(v))[0]).to_dict()

def collapse_to_gene(expr, probe2gene):
    e = expr.copy()
    e['gene'] = [probe2gene.get(p) for p in e.index]
    e = e.dropna(subset=['gene'])
    # highest mean-expression probe per gene
    means = e.drop(columns=['gene']).mean(axis=1)
    e['mean'] = means
    e = e.sort_values('mean', ascending=False).drop_duplicates('gene').set_index('gene').drop(columns=['mean'])
    return e

def welch_test(gx, groups):
    """gx: Series indexed sample; groups: boolean (case True)."""
    a = gx[groups].dropna().values; b = gx[~groups].dropna().values
    if len(a) < 3 or len(b) < 3: return np.nan, np.nan, np.nan
    t, p = stats.ttest_ind(a, b, equal_var=False)
    pooled = np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2))
    d = (a.mean()-b.mean())/pooled if pooled > 0 else np.nan
    return a.mean()-b.mean(), p, d

def bh(pvals):
    p = np.asarray(pvals, float); n = np.isfinite(p).sum()
    order = np.argsort(p); ranked = p[order]
    q = np.empty_like(ranked); prev = 1.0
    for k in range(len(ranked)-1, -1, -1):
        if not np.isfinite(ranked[k]): q[k]=np.nan; continue
        val = min(prev, ranked[k]*n/(k+1)); q[k]=val; prev=val
    out = np.empty_like(q); out[order]=q
    return out

def neuronal_index(gene_df, samples):
    cols = [g for g in NEURONAL if g in gene_df.index]
    z = gene_df.loc[cols, samples].apply(lambda r: (r-r.mean())/r.std(ddof=0), axis=1)
    return z.mean(axis=0)

def run_contrast(path, probe2gene, case_pred, label, covars=None):
    expr, meta = read_series_matrix(path)
    expr = log2_if_needed(expr)
    ch = characteristics_dict(meta)
    gene_df = collapse_to_gene(expr, probe2gene)
    samples = [s for s in gene_df.columns if s in ch.index]
    gene_df = gene_df[samples]; ch = ch.loc[samples]
    case = case_pred(ch)
    ncase, nctrl = int(case.sum()), int((~case).sum())
    nidx = neuronal_index(gene_df, samples)
    rows = []
    for g in gene_df.index:
        lfc, p, d = welch_test(gene_df.loc[g], case)
        rows.append((g, lfc, p, d))
    res = pd.DataFrame(rows, columns=['gene','log2fc','p','cohen_d']).set_index('gene')
    res['fdr'] = bh(res['p'].values)
    # adjusted model for focus genes: expression ~ case + neuronal index (+ covariates)
    adj = {}
    Xbase = pd.DataFrame({'intercept':1.0, 'case':case.astype(float), 'nidx':nidx.values}, index=samples)
    if covars:
        for cname, builder in covars.items():
            Xbase[cname] = builder(ch).reindex(samples).astype(float)
    Xbase = Xbase.dropna()
    for g in FOCUS:
        if g not in gene_df.index: continue
        y = gene_df.loc[g, Xbase.index]
        m = sm.OLS(y.astype(float), Xbase.astype(float)).fit()
        adj[g] = (m.params['case'], m.pvalues['case'])
    adjdf = pd.DataFrame(adj, index=['adj_case_beta','adj_case_p']).T
    res = res.join(adjdf)
    res.attrs['n_case']=ncase; res.attrs['n_ctrl']=nctrl; res.attrs['label']=label
    return res, ch, gene_df, case
