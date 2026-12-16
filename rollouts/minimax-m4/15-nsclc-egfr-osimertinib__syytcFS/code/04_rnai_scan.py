"""Genome-wide RNAi (DEMETER2) scan: which genes distinguish EGFR-mutant from WT lung
adenocarcinoma?  Independent perturbation platform from the CRISPR screens."""
import pandas as pd, numpy as np, json
from scipy import stats

t = pd.read_csv('out/genotype_table.csv')
luad = t[(t.OncotreeSubtype == 'Lung Adenocarcinoma')].dropna(subset=['CCLEName'])
want = set(luad.CCLEName)
print('LUAD lines in RNAi file target set:', len(want))
parts = []
for chunk in pd.read_csv('data/rnai/RNAi_processed.tsv', sep='\t', chunksize=2_000_000):
    sub = chunk[chunk.cell_line.isin(want)]
    if len(sub): parts.append(sub)
df = pd.concat(parts, ignore_index=True)
print('rows kept', len(df), 'genes', df.gene.nunique(), 'lines', df.cell_line.nunique())
mat = df.pivot_table(index='cell_line', columns='gene', values='dependency')
mat.to_pickle('out/rnai_luad_matrix.pkl')
info = luad.set_index('CCLEName')[['ModelID', 'CellLineName', 'egfr_class', 'egfr_variants', 'EGFR_cn', 'EGFR_expr', 'PatientID']]
mat = mat.join(info, how='inner')
m = mat[mat.egfr_class.isin(['ex19del', 'L858R'])]
w = mat[mat.egfr_class == 'WT']
print('mutant lines', len(m), 'WT lines', len(w))

def cliffs_delta(x, y):
    x = np.asarray(x); y = np.asarray(y)
    return (np.sign(x[:, None] - y[None, :])).sum() / (len(x) * len(y))

res = []
for g in [c for c in mat.columns if c not in ('ModelID', 'CellLineName', 'egfr_class', 'egfr_variants', 'EGFR_cn', 'EGFR_expr', 'PatientID')]:
    a = m[g].dropna().values; b = w[g].dropna().values
    if len(a) < 5 or len(b) < 20: continue
    pv = stats.mannwhitneyu(a, b).pvalue
    if not np.isfinite(pv): continue
    res.append((g, cliffs_delta(a, b), np.median(a) - np.median(b), pv, len(a), len(b)))
scan = pd.DataFrame(res, columns=['gene', 'cliffs_delta', 'median_diff', 'p', 'n_mut', 'n_wt'])
scan['q'] = stats.false_discovery_control(scan.p.clip(0, 1).values)
scan = scan.sort_values('cliffs_delta')
scan.to_csv('out/rnai_genome_wide_scan_LUAD.csv', index=False)
print('\n%d genes tested (n_mut=%d, n_wt=%d). Top 25 mutant-dependent genes:' % (len(scan), scan.n_mut.iloc[0], scan.n_wt.iloc[0]))
print(scan.head(25).to_string(index=False))
r = scan.reset_index(drop=True)
i = int(r[r.gene == 'EGFR'].index[0])
print('\nEGFR rank by Cliff\'s delta: %d / %d (percentile %.3f%%)' % (i + 1, len(r), 100 * (i + 1) / len(r)))
print('EGFR row:', r[r.gene == 'EGFR'].to_string(index=False))
print('\nGenes with q<0.05 and delta<-0.5 (%d):' % len(r[(r.q < 0.05) & (r.cliffs_delta < -0.5)]))
print(r[(r.q < 0.05) & (r.cliffs_delta < -0.5)].head(30).to_string(index=False))
print('\nKnown EGFR-pathway genes in the scan:')
print(r[r.gene.isin(['EGFR', 'ERBB2', 'ERBB3', 'GRB2', 'SOS1', 'PLCG1', 'PTPN11', 'SHC1', 'GAB1', 'PIK3CA', 'AKT1', 'MAPK1', 'KRAS', 'BRAF', 'MET', 'AXL', 'IGF1R'])]
      .sort_values('cliffs_delta').to_string(index=False))
