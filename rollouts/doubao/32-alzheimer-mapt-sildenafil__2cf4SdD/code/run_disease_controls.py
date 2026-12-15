import sys, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/app/analysis/lib')
import numpy as np, pandas as pd
import statsmodels.api as sm
from de import read_series_matrix, characteristics_dict, welch_test, bh
from run_ad_analysis import collapse, NEURONAL, ASTRO, MICRO, AD_GENES
MAP570 = dict(pd.read_csv('/app/data/gpl570_probe_symbol.tsv', sep='\t', dtype=str).dropna().values)
MAP96  = dict(pd.read_csv('/app/data/gpl96_probe_symbol.tsv', sep='\t', dtype=str).dropna().values)

def nindex(gx, samples):
    cols=[g for g in NEURONAL if g in gx.index]
    return gx.loc[cols, samples].apply(lambda r:(r-r.mean())/r.std(ddof=0), axis=1).mean(axis=0)

def run(path, pmap, case_fn, label, region_fn=None, cov_fn=None):
    expr, meta = read_series_matrix(path)
    for c in expr.columns:  # per-sample log2 if a sample is on a linear scale
        if expr[c].median() > 20:
            expr[c] = np.log2(expr[c].clip(lower=1))
    ch = characteristics_dict(meta)
    gx = collapse(expr, pmap)
    samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
    out=[]
    groups = region_fn(ch) if region_fn is not None else pd.Series('ALL', index=ch.index)
    for reg, idx in groups.groupby(groups).groups.items():
        sub = ch.loc[idx]; case = case_fn(sub)
        if case.sum()<3 or (~case).sum()<3: continue
        ni = pd.Series(nindex(gx, sub.index), index=sub.index)
        for g in ['MAPT']+NEURONAL+ASTRO+MICRO+AD_GENES:
            if g not in gx.index: continue
            lfc,p,d = welch_test(gx.loc[g, sub.index], pd.Series(case,index=sub.index))
            X = pd.DataFrame({'intercept':1.0,'case':case.astype(float),'nidx':ni.values}, index=sub.index)
            if cov_fn:
                for cname, vec in cov_fn(sub).items(): X[cname]=vec.reindex(sub.index)
            X=X.dropna()
            m = sm.OLS(gx.loc[g, X.index].astype(float), X.astype(float)).fit()
            out.append((label, reg, g, int(case.sum()), int((~case).sum()), lfc, p, d, m.params['case'], m.pvalues['case']))
    return pd.DataFrame(out, columns=['dataset','region','gene','n_case','n_ctrl','log2fc','p','cohen_d','adj_beta','adj_p'])

case_pd = lambda ch: ch['disease state'].str.lower().str.replace("'","",regex=False).str.replace(' ','',regex=False).str.contains('parkinson')
r1 = run('/app/data/GSE20141_series_matrix.txt.gz', MAP570, case_pd, 'GSE20141_PD_SNpc')
def regions295(ch): return ch['brain region']
def cov295(ch):
    return {'age': pd.to_numeric(ch['age'], errors='coerce'),
            'sex_m': (ch['gender'].str.lower()=='male').astype(float)}
r2 = run('/app/data/GSE20295_series_matrix.txt.gz', MAP96, case_pd, 'GSE20295_PD', region_fn=regions295, cov_fn=cov295)
allres = pd.concat([r1,r2], ignore_index=True)
allres['fdr'] = allres.groupby(['dataset','region'])['p'].transform(lambda v: bh(v.values))
allres.to_csv('/app/analysis/pd_contrasts.tsv', sep='\t', index=False)
sel = ['MAPT','NEFL','SNAP25','SYT1','GFAP','AQP4','AIF1','TYROBP','APP']
for ds in allres.dataset.unique():
    print('\n===', ds, '===')
    print(allres[(allres.dataset==ds) & (allres.gene.isin(sel))].round(4).to_string(index=False))
