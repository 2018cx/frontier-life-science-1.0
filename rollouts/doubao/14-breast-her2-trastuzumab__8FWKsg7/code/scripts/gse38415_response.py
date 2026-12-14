import csv, glob, json
import numpy as np
import pandas as pd

D = '/app/analysis/data'
R = '/app/analysis/results'

# MIMAT -> miRNA name from the raw Toray GPR (Name column quoted field 5)
name_map = {}
with open(f'{D}/GSM941788_HH91M06_Toray_3D-Gene.gpr', encoding='latin-1') as fh:
    for line in fh:
        parts = next(csv.reader([line], delimiter='\t'), None)
        if parts and len(parts) > 4 and parts[3].startswith('MIMAT'):
            name_map.setdefault(parts[3], parts[4])
print('miRNA annotations from GPR:', len(name_map))

design = {
    'GSM941784': ('MCF7', 'HER2-low', 'untreated'),
    'GSM941785': ('MCF7', 'HER2-low', 'trastuzumab'),
    'GSM941786': ('MDAMB231', 'HER2-low', 'untreated'),
    'GSM941787': ('MDAMB231', 'HER2-low', 'trastuzumab'),
    'GSM941788': ('SKBR3', 'HER2-high', 'untreated'),
    'GSM941789': ('SKBR3', 'HER2-high', 'trastuzumab'),
    'GSM941790': ('BT474', 'HER2-high', 'untreated'),
    'GSM941791': ('BT474', 'HER2-high', 'trastuzumab'),
}
frames = {}
for path in sorted(glob.glob(f'{D}/gse38415/GSM*_sample_table.txt')):
    gsm = path.split('/')[-1].split('_')[0]
    tab = pd.read_csv(path, sep='\t', index_col=0)
    frames[gsm] = tab['VALUE']
mat = pd.DataFrame(frames)
print('matrix:', mat.shape)

lines = {}
for gsm, (line, status, arm) in design.items():
    lines.setdefault(line, {})[arm] = gsm
summary = []
deltas = {}
for line, arms in lines.items():
    d = mat[arms['trastuzumab']] - mat[arms['untreated']]
    deltas[line] = d
    status = design[arms['trastuzumab']][1]
    row = {'line': line, 'her2_status': status, 'n_mirna': int(d.notna().sum()),
           'median_abs_delta': float(d.abs().median()),
           'p90_abs_delta': float(d.abs().quantile(0.9)),
           'pct_abs_delta_gt_0.5': float(100 * (d.abs() > 0.5).mean()),
           'pct_abs_delta_gt_1': float(100 * (d.abs() > 1).mean()),
           'median_signed_delta': float(d.median())}
    summary.append(row)
print('\nper-line trastuzumab-minus-untreated miRNA response (log2 scale):')
for r in summary:
    print(f"  {r['line']:9s} {r['her2_status']:9s} median|d|={r['median_abs_delta']:.3f} p90|d|={r['p90_abs_delta']:.3f} "
          f"%|d|>0.5={r['pct_abs_delta_gt_0.5']:.1f}% %|d|>1={r['pct_abs_delta_gt_1']:.1f}%")

her2pos = pd.DataFrame({l: deltas[l] for l in ['SKBR3', 'BT474']})
her2neg = pd.DataFrame({l: deltas[l] for l in ['MCF7', 'MDAMB231']})
from scipy import stats
stat, p = stats.mannwhitneyu(her2pos.abs().mean(axis=1).dropna(),
                             her2neg.abs().mean(axis=1).dropna(), alternative='greater')
print(f'\nmean |delta| per miRNA: HER2-high median={her2pos.abs().mean(axis=1).median():.3f} vs '
      f'HER2-low median={her2neg.abs().mean(axis=1).median():.3f}; MW one-sided p={p:.2e}')

# concordant direction between the two HER2-high lines
conc = ((np.sign(her2pos['SKBR3']) == np.sign(her2pos['BT474'])) & (her2pos.abs().sum(axis=1) > 1.0))
print(f'HER2-high lines: miRNAs with concordant direction and combined |delta|>1: {int(conc.sum())}')
top = her2pos.loc[conc].assign(mean_abs=her2pos.abs().mean(axis=1)).sort_values('mean_abs', ascending=False).head(12)
print('\ntop concordant HER2-high responses (MIMAT, name, SKBR3 d, BT474 d):')
for mimat, row in top.iterrows():
    print(f"  {mimat} {name_map.get(mimat,'?'):22s} {row['SKBR3']:+.2f} {row['BT474']:+.2f}")

# named miRs of interest
for query in ['hsa-miR-26a', 'hsa-miR-30b', 'hsa-miR-30d', 'hsa-miR-21', 'hsa-let-7g']:
    ids = [k for k, v in name_map.items() if v == query]
    for mimat in ids:
        if mimat in mat.index:
            print(f"\n{query} ({mimat}) deltas:",
                  {l: round(float(deltas[l][mimat]), 2) for l in deltas})

pd.DataFrame(deltas).to_csv(f'{R}/gse38415_mirna_deltas.csv')
with open(f'{R}/gse38415_summary.json', 'w') as fh:
    json.dump({'per_line': summary,
               'mw_p_her2high_vs_low': float(p),
               'concordant_her2high_n': int(conc.sum()),
               'top_concordant': [{'mimat': m, 'name': name_map.get(m),
                                   'skbr3': float(her2pos.loc[m, 'SKBR3']),
                                   'bt474': float(her2pos.loc[m, 'BT474'])} for m in top.index]}, fh, indent=1)
print('\nsaved gse38415 outputs')
