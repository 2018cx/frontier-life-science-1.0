import glob, json
import numpy as np
import pandas as pd
from scipy import stats

D = '/app/analysis/data'
R = '/app/analysis/results'
WT = ['GSM375719', 'GSM375720']
RES = ['GSM375721', 'GSM375722', 'GSM375723', 'GSM375724',
       'GSM375725', 'GSM375726', 'GSM375727', 'GSM375728']

frames = {}
for path in sorted(glob.glob(f'{D}/gse15043/GSM*_sample_table.txt')):
    gsm = path.split('/')[-1].split('_')[0]
    tab = pd.read_csv(path, sep='\t', index_col=0)
    frames[gsm] = tab['VALUE']
mat = pd.DataFrame(frames)
print('matrix:', mat.shape, '| WT n=', len(WT), '| resistant n=', len(RES))
assert mat.index.is_unique

mean_wt = mat[WT].mean(axis=1)
mean_res = mat[RES].mean(axis=1)
log2fc = mean_res - mean_wt
tstat, pval = stats.ttest_ind(mat[RES].T, mat[WT].T, equal_var=False, axis=0, nan_policy='omit')
pval = np.asarray(pval)
ok = ~np.isnan(pval)
q = np.full(len(pval), np.nan)
order = np.argsort(pval[ok])
ranked = np.where(ok)[0][order]
m = ok.sum()
prev = 1.0
for rank_rev, idx in enumerate(ranked[::-1], start=1):
    rank = m - rank_rev + 1
    val = min(prev, pval[idx] * m / rank)
    q[idx] = val
    prev = val
res = pd.DataFrame({'mean_wt': mean_wt, 'mean_res': mean_res, 'log2fc_res_minus_wt': log2fc,
                    'p_welch': pval, 'q_bh': q}, index=mat.index)

mapping = pd.read_csv(f'{D}/biomart_u133plus2.tsv', sep='\t', dtype=str).dropna(subset=['Gene name'])
mapping.columns = ['probe', 'symbol', 'entrez']
mapping = mapping.drop_duplicates('probe').set_index('probe')
res = res.join(mapping[['symbol']], how='left')
res.to_csv(f'{R}/gse15043_de_allprobes.csv')

n_sig = int(((res['q_bh'] < 0.05) & (res['log2fc_res_minus_wt'].abs() >= 1)).sum())
print(f'\nprobes FDR<0.05 & |log2FC|>=1: {n_sig} of {len(res)} ({100*n_sig/len(res):.2f}%)')
print('FDR<0.05 any magnitude:', int((res['q_bh'] < 0.05).sum()))

focus = ['ERBB2', 'ERBB3', 'EGFR', 'ESR1', 'PGR', 'MYC', 'CCND1', 'MKI67', 'AKT1',
         'MAPK1', 'PIK3CA', 'PTEN', 'FOXO3', 'BCL2', 'CDK4', 'CDKN1A', 'TGFB1', 'VIM', 'CDH1']
print('\nfocus genes (probe with highest mean expression per gene):')
rows = []
for g in focus:
    sub = res[res['symbol'] == g]
    if len(sub) == 0:
        print(f'  {g}: no probe mapping'); continue
    pick = sub.sort_values('mean_wt', ascending=False).iloc[0]
    rows.append((g, pick.name, round(pick['mean_wt'], 2), round(pick['mean_res'], 2),
                 round(pick['log2fc_res_minus_wt'], 2), float(pick['p_welch']),
                 None if np.isnan(pick['q_bh']) else float(pick['q_bh'])))
    print(f"  {g:8s} {pick.name:14s} WT={pick['mean_wt']:6.2f} Res={pick['mean_res']:6.2f} "
          f"log2FC={pick['log2fc_res_minus_wt']:6.2f} p={pick['p_welch']:.2e} q={pick['q_bh']:.2e}")

# ERBB2-specific: all its probes
print('\nall ERBB2 probes:')
for probe, row in res[res['symbol'] == 'ERBB2'].iterrows():
    print(f"  {probe}: log2FC={row['log2fc_res_minus_wt']:.2f} p={row['p_welch']:.2e} q={row['q_bh']:.2e}")

# global direction among significant probes
sig = res[(res['q_bh'] < 0.05) & (res['log2fc_res_minus_wt'].abs() >= 1)]
print(f'\ndirection of DE probes: up in resistant={int((sig["log2fc_res_minus_wt"]>0).sum())}, '
      f'down={int((sig["log2fc_res_minus_wt"]<0).sum())}')

with open(f'{R}/gse15043_summary.json', 'w') as fh:
    json.dump({'n_probes': int(len(res)), 'n_de_fdr05_fc1': n_sig,
               'n_fdr05': int((res['q_bh'] < 0.05).sum()),
               'de_up': int((sig['log2fc_res_minus_wt'] > 0).sum()),
               'de_down': int((sig['log2fc_res_minus_wt'] < 0).sum()),
               'focus': [{'gene': g, 'probe': p, 'mean_wt': w, 'mean_res': r, 'log2fc': f, 'p': pp, 'q': qq}
                         for (g, p, w, r, f, pp, qq) in rows]}, fh, indent=1)
print('\nsaved results/gse15043_de_allprobes.csv and gse15043_summary.json')
