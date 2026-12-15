import sys, os, json, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, '/app/analysis/lib')
import numpy as np, pandas as pd
from de import (read_series_matrix, characteristics_dict, log2_if_needed,
                welch_test, bh, neuronal_index)

MAP570 = dict(pd.read_csv('/app/data/gpl570_probe_symbol.tsv', sep='\t', dtype=str).dropna().values)
NEURONAL = ['NEFL','NEFM','SNAP25','SYT1','SYN1','GAP43','SLC17A7','GAD1']
ASTRO = ['GFAP','AQP4']; MICRO = ['AIF1','TREM2','TYROBP','C1QA']; OLIGO=['MBP','MOG']
AD_GENES = ['APP','APOE','PSEN1','BACE1','CLU','SORL1','BIN1','PICALM','CR1']
FOCUS = ['MAPT'] + NEURONAL + ASTRO + MICRO + OLIGO + AD_GENES

def collapse(expr, pmap):
    e = expr.copy()
    e['gene'] = [pmap.get(p) for p in e.index]
    e = e.dropna(subset=['gene'])
    e['__mean'] = e.drop(columns=['gene']).mean(axis=1)
    e = e.sort_values('__mean', ascending=False).drop_duplicates('gene').set_index('gene').drop(columns='__mean')
    return e

def analyze(path, label, case_fn, group_col=None):
    expr, meta = read_series_matrix(path)
    expr = log2_if_needed(expr)
    ch = characteristics_dict(meta)
    gx = collapse(expr, MAP570)
    samples = [s for s in gx.columns if s in ch.index]
    gx, ch = gx[samples], ch.loc[samples]
    case = case_fn(ch)
    nidx = neuronal_index(gx, samples)
    rows = []
    for g in gx.index:
        lfc, p, d = welch_test(gx.loc[g], case)
        rows.append((g, lfc, p, d))
    res = pd.DataFrame(rows, columns=['gene','log2fc','p','cohen_d']).set_index('gene')
    res['fdr'] = bh(res['p'].values)
    out = res.loc[[g for g in FOCUS if g in res.index]].copy()
    out['n_case'] = int(case.sum()); out['n_ctrl'] = int((~case).sum()); out['contrast']=label
    # neuronal-index summary
    nidx = pd.Series(nidx, index=samples)
    nlfc, npp, nd = welch_test(nidx, case)
    return out, res, ch, gx, case, nidx, (nlfc, npp, nd)

if __name__ == '__main__':
    # ---- GSE5281: LCM-captured layer III pyramidal neurons, per region ----
    def case5281(ch):
        ds = ch['Disease State'].fillna(ch['disease state']).str.lower()
        return ds.str.contains("alzheimer")
    out5281, full5281, ch5281, gx5281, case5281, nidx5281, ns5281 = analyze(
        '/app/data/GSE5281_series_matrix.txt.gz', 'GSE5281_all_LCM_neurons', case5281)
    print('=== GSE5281 pooled (LCM neurons) n=%d AD / %d ctrl; neuronal-index lfc=%.3f p=%.2e ===' %
          (out5281.n_case.iloc[0], out5281.n_ctrl.iloc[0], ns5281[0], ns5281[1]))
    print(out5281[['log2fc','cohen_d','p','fdr']].round(4).to_string())
    out5281.to_csv('/app/analysis/gse5281_focus.tsv', sep='\t')
    full5281.to_csv('/app/analysis/gse5281_allgenes.tsv', sep='\t')
