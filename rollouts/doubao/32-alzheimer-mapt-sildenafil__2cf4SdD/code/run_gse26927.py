import sys, warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'/app/analysis/lib')
import numpy as np, pandas as pd
import statsmodels.api as sm
from de import read_series_matrix, characteristics_dict, welch_test, bh
from run_ad_analysis import collapse, NEURONAL, ASTRO, MICRO, AD_GENES
PMAP = dict(pd.read_csv('/app/data/gpl6255_probe_symbol.tsv', sep='\t', dtype=str).dropna().values)
def nindex(gx, samples):
    cols=[g for g in NEURONAL if g in gx.index]
    return gx.loc[cols, samples].apply(lambda r:(r-r.mean())/r.std(ddof=0), axis=1).mean(axis=0)
expr, meta = read_series_matrix('/app/data/GSE26927_series_matrix.txt.gz')
for c in expr.columns:
    if expr[c].median() > 20: expr[c] = np.log2(expr[c].clip(lower=1))
ch = characteristics_dict(meta)
gx = collapse(expr, PMAP); samples=[s for s in gx.columns if s in ch.index]; gx=gx[samples]; ch=ch.loc[samples]
ch['status'] = np.where(ch['title'].str.contains('Control'),'control',
                 np.where(ch['title'].str.contains('Disease'),'disease','other'))
print(pd.crosstab(ch['disease'], ch['status']))
rows=[]
for dis, idx in ch.groupby('disease').groups.items():
    sub = ch.loc[idx]
    case = (sub['status']=='disease')
    if case.sum()<4 or (~case).sum()<4: continue
    ni = pd.Series(nindex(gx, sub.index), index=sub.index)
    for g in ['MAPT']+NEURONAL+ASTRO+MICRO+AD_GENES:
        if g not in gx.index: continue
        lfc,p,d = welch_test(gx.loc[g, sub.index], pd.Series(case,index=sub.index))
        X = pd.DataFrame({'intercept':1.0,'case':case.astype(float),'nidx':ni.values}, index=sub.index).dropna()
        m = sm.OLS(gx.loc[g, X.index].astype(float), X.astype(float)).fit()
        rows.append((dis, g, int(case.sum()), int((~case).sum()), lfc, p, d, m.params['case'], m.pvalues['case']))
res = pd.DataFrame(rows, columns=['disease','gene','n_case','n_ctrl','log2fc','p','cohen_d','adj_beta','adj_p'])
res['fdr'] = res.groupby('disease')['p'].transform(lambda v: bh(v.values))
res.to_csv('/app/analysis/gse26927_contrasts.tsv', sep='\t', index=False)
sel=['MAPT','NEFL','SNAP25','SYT1','GFAP','AQP4','AIF1','TYROBP','APP']
piv = res[res.gene.isin(sel)].pivot_table(index='gene', columns='disease', values='cohen_d')
print('\nCohen d (disease vs matched control), GSE26927 single platform:')
print(piv.round(3).to_string())
pivp = res[res.gene.isin(sel)].pivot_table(index='gene', columns='disease', values='p')
print('\nraw p-values:'); print(pivp.round(4).to_string())
piva = res[res.gene.isin(sel)].pivot_table(index='gene', columns='disease', values='adj_p')
print('\nadjusted p-values (control neuronal index):'); print(piva.round(4).to_string())
