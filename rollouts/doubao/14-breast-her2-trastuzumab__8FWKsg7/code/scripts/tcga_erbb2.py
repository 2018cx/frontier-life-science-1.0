import gzip, json
import numpy as np
import pandas as pd
from scipy import stats

D = '/app/analysis/data'
R = '/app/analysis/results'

expr = pd.read_csv(f'{D}/HiSeqV2.gz', sep='\t', index_col=0)
cn = pd.read_csv(f'{D}/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes.gz', sep='\t', index_col=0)

def sample_type(barcode):
    code = int(barcode.split('-')[3][:2])
    return 'normal' if code >= 10 else 'tumor'

tumor_samples = [s for s in cn.columns if sample_type(s) == 'tumor']
normal_samples = [s for s in expr.columns if sample_type(s) == 'normal']
print(f'GISTIC matrix: {cn.shape[0]} genes x {cn.shape[1]} samples; tumor samples: {len(tumor_samples)}')
print(f'HiSeqV2 matrix: {expr.shape[0]} genes x {expr.shape[1]} samples; normal samples: {len(normal_samples)}')

erbb2_cn = cn.loc['ERBB2', tumor_samples].astype(int)
call_counts = erbb2_cn.value_counts().sort_index()
print('\nERBB2 GISTIC call distribution (primary tumors):')
for k, v in call_counts.items():
    print(f'  call {k:+d}: {v} ({100*v/len(erbb2_cn):.1f}%)')

# genome-wide amplification frequency ranking
amp_freq = (cn[tumor_samples] == 2).mean(axis=1).sort_values(ascending=False)
rank = int((amp_freq > amp_freq["ERBB2"]).sum() + 1)
print(f'\nERBB2 high-level amplification frequency: {amp_freq["ERBB2"]:.3f} '
      f'(rank {rank} of {len(amp_freq)} genes; top {100*rank/len(amp_freq):.2f} percentile)')
print('Most frequently amplified genes (frequency):')
for g, f in amp_freq.head(12).items():
    print(f'  {g}: {f:.3f}')

common = [s for s in tumor_samples if s in expr.columns]
erbb2_expr = expr.loc['ERBB2', common].astype(float)
erbb2_cn_j = cn.loc['ERBB2', common].astype(int)
rho, p_rho = stats.spearmanr(erbb2_cn_j, erbb2_expr)
print(f'\nJoined tumor samples with both data types: {len(common)}')
print(f'Spearman rho(ERBB2 GISTIC call, ERBB2 mRNA) = {rho:.3f} (p={p_rho:.2e})')

group_amp = erbb2_expr[erbb2_cn_j == 2]
group_neutral = erbb2_expr[erbb2_cn_j == 0]
group_gain = erbb2_expr[erbb2_cn_j == 1]
u, p_u = stats.mannwhitneyu(group_amp, group_neutral, alternative='two-sided')
print(f'\nERBB2 mRNA log2 expression: median amp(call2)={group_amp.median():.2f} (n={len(group_amp)}), '
      f'gain(call1)={group_gain.median():.2f} (n={len(group_gain)}), neutral={group_neutral.median():.2f} (n={len(group_neutral)})')
print(f'Mann-Whitney amp vs neutral: U={u:.0f}, p={p_u:.2e}; log2 median difference={group_amp.median()-group_neutral.median():.2f}')

# expression-defined high subset: mean+2SD of neutral group
cut = group_neutral.mean() + 2 * group_neutral.std()
high_expr = erbb2_expr >= cut
print(f'\nNeutral-group mean+2SD cutoff = {cut:.2f} log2; {high_expr.sum()} tumors ({100*high_expr.mean():.1f}%) above it')
contingency = pd.crosstab(high_expr, erbb2_cn_j == 2)
print('contingency (expression-high vs GISTIC amp):\n', contingency)
if contingency.shape == (2, 2):
    odds, p_f = stats.fisher_exact(contingency.values)
    print(f'Fisher exact OR={odds:.1f}, p={p_f:.2e}')

# normal tissue contrast
norm_expr = expr.loc['ERBB2', normal_samples].astype(float)
print(f'\nERBB2 mRNA: solid-normal median={norm_expr.median():.2f} (n={len(norm_expr)}), '
      f'amplified-tumor median={group_amp.median():.2f}, non-amp tumor median={group_neutral.median():.2f}')
print(f'amp tumor vs normal log2 delta={group_amp.median()-norm_expr.median():.2f} '
      f'(linear ~{2**(group_amp.median()-norm_expr.median()):.1f}x)')

# relationship to ESR1/PGR (distinct molecular subset)
esr1 = expr.loc['ESR1', common].astype(float)
pgr = expr.loc['PGR', common].astype(float)
amp_mask = (erbb2_cn_j == 2).values
print(f'\nAmong ERBB2-amplified tumors: ESR1 median={esr1[amp_mask].median():.2f} vs '
      f'non-amplified {esr1[~amp_mask].median():.2f}; PGR {pgr[amp_mask].median():.2f} vs {pgr[~amp_mask].median():.2f}')
esr1_hi = esr1 >= (esr1.median())
print(f'ESR1-high fraction: amp tumors={100*esr1_hi[amp_mask].mean():.1f}% vs non-amp {100*esr1_hi[~amp_mask].mean():.1f}%')

out = {
    'n_tumor_cn': len(tumor_samples), 'n_tumor_joined': len(common), 'n_normal': len(normal_samples),
    'gistig_call_counts': {str(k): int(v) for k, v in call_counts.items()},
    'erbb2_amp_frequency': float(amp_freq['ERBB2']), 'erbb2_amp_rank': rank, 'n_genes_ranked': len(amp_freq),
    'top_amp_genes': [(g, float(f)) for g, f in amp_freq.head(12).items()],
    'spearman_cn_expr': {'rho': float(rho), 'p': float(p_rho)},
    'expr_median': {'amp2': float(group_amp.median()), 'gain1': float(group_gain.median()),
                    'neutral0': float(group_neutral.median()), 'normal': float(norm_expr.median())},
    'mw_amp_vs_neutral_p': float(p_u),
    'expr_cutoff_neutral_mean2sd': float(cut), 'pct_high_expr': float(100*high_expr.mean()),
    'fisher_or': float(odds) if contingency.shape == (2, 2) else None,
    'fisher_p': float(p_f) if contingency.shape == (2, 2) else None,
}
with open(f'{R}/tcga_erbb2.json', 'w') as fh:
    json.dump(out, fh, indent=1)
print('\nsaved', f'{R}/tcga_erbb2.json')
