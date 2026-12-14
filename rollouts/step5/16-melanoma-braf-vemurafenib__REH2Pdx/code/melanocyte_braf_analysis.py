from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

ROOT = Path('/app')
OUT = ROOT / 'analysis/melanocyte_results'
OUT.mkdir(parents=True, exist_ok=True)
SIGNATURE = ['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5','CCND1','MYC','PHLDA1','ERRFI1','TFAP2A']
HOUSEKEEPING = ['ACTB','GAPDH','HPRT1','TBP']
SENESCENCE = ['CDKN1A','CDKN2A','TP53','RB1','PTEN','SERPINE1','TIMP1']

matrix_file = ROOT / 'data/E-GEOD-13827/extracted/E-GEOD-13827-processed-data-1712134754.txt'
with open(matrix_file) as handle:
    sample_columns = handle.readline().rstrip('\n').split('\t')
    sample_columns[0] = 'Composite Element REF'
raw = pd.read_csv(matrix_file, sep='\t', header=None, skiprows=2, names=sample_columns)
raw = raw.set_index('Composite Element REF')
raw = raw.drop(index=[x for x in raw.index if str(x).startswith('AFFX-')], errors='ignore')
raw.index = raw.index.astype(str)
raw = raw.apply(pd.to_numeric, errors='coerce')
raw = np.log2(raw.clip(lower=1))

mapping = pd.read_csv(ROOT / 'analysis/hgu133plus2_signature_biomart.tsv', sep='\t', header=None, names=['probe','gene'])
mapping['probe'] = mapping.probe.astype(str).str.replace(r'\.0$', '', regex=True)
mapping = mapping[mapping.gene.notna() & mapping.probe.ne('nan')].drop_duplicates()
mapped = raw.join(mapping.set_index('probe'), how='inner')
gene_matrix = mapped.groupby('gene').mean()

control_samples = ['GSM347901.CEL','GSM347902.CEL']
braf_samples = ['GSM347899.CEL','GSM347900.CEL']
control_mean = gene_matrix[control_samples].mean(axis=1)
braf_mean = gene_matrix[braf_samples].mean(axis=1)
effect = braf_mean - control_mean
probe_effect = raw[braf_samples].mean(axis=1) - raw[control_samples].mean(axis=1)
probe_tstat, probe_pvalue = stats.ttest_ind(raw[braf_samples], raw[control_samples], axis=1, equal_var=False)
probe_pvalue = pd.Series(probe_pvalue, index=raw.index)
probe_qvalue = pd.Series(multipletests(probe_pvalue.fillna(1), method='fdr_bh')[1], index=raw.index)
probe_table = pd.DataFrame({
    'probe': raw.index,
    'control_mean_log2_rma': raw[control_samples].mean(axis=1).values,
    'braf_v600e_mean_log2_rma': raw[braf_samples].mean(axis=1).values,
    'log2fc_braf_minus_control': probe_effect.values,
    't': probe_tstat,
    'p': probe_pvalue.values,
    'bh_q': probe_qvalue.values,
})
probe_table.to_csv(OUT/'BRAF_V600E_melanocyte_probe_effects.tsv', sep='\t', index=False)
mapped_probes = probe_table.set_index('probe').join(mapping.set_index('probe'), how='inner')
gene_rows = []
for gene, frame in mapped_probes.groupby('gene'):
    gene_rows.append({
        'gene': gene,
        'control_mean_log2_rma': frame.control_mean_log2_rma.mean(),
        'braf_v600e_mean_log2_rma': frame.braf_v600e_mean_log2_rma.mean(),
        'log2fc_braf_minus_control': frame.log2fc_braf_minus_control.mean(),
        'n_probes': len(frame),
        'min_probe_p': frame.p.min(),
        'min_probe_bh_q': frame.bh_q.min(),
    })
gene_table = pd.DataFrame(gene_rows).sort_values('min_probe_p')
gene_table.to_csv(OUT/'BRAF_V600E_melanocyte_gene_effects.tsv', sep='\t', index=False)

def score(genes):
    values = effect.reindex(genes).dropna()
    return {
        'n_genes_detected': int(len(values)),
        'mean_log2fc': float(values.mean()),
        'genome_median_log2fc': float(probe_effect.median()),
        'centered_score': float(values.mean() - probe_effect.median()),
        'median_log2fc': float(values.median()),
    }

rng = np.random.default_rng(20261210)
values = probe_effect.dropna().to_numpy()
observed = score(SIGNATURE)['centered_score']
draws = np.empty(10000)
for i in range(len(draws)):
    selected = rng.choice(values, len(SIGNATURE), replace=False)
    draws[i] = selected.mean() - np.median(values)
permutation_p = float((np.sum(draws >= observed) + 1) / (len(draws) + 1))

replicate_scores = []
for rep, control, braf in [('rep1','GSM347901.CEL','GSM347899.CEL'),('rep2','GSM347902.CEL','GSM347900.CEL')]:
    rep_effect = gene_matrix[braf] - gene_matrix[control]
    rep_values = rep_effect.reindex(SIGNATURE).dropna()
    replicate_scores.append({'replicate': rep, 'centered_score': float(rep_values.mean()-rep_effect.median()), 'raw_signature_mean_log2fc': float(rep_values.mean()), 'genome_median_log2fc': float(rep_effect.median())})
replicate_scores = pd.DataFrame(replicate_scores)
replicate_scores.to_csv(OUT/'BRAF_V600E_melanocyte_pair_scores.tsv', sep='\t', index=False)

summary = {
    'dataset': 'E-GEOD-13827',
    'design': 'Pooled primary human melanocytes from five donors; GFP-control versus BRAF V600E lentivirus; two arrays per arm',
    'n_control_arrays': len(control_samples),
    'n_braf_v600e_arrays': len(braf_samples),
    'mapk_feedback_signature': score(SIGNATURE),
    'signature_permutation_p_one_sided_positive': permutation_p,
    'housekeeping_signature': score(HOUSEKEEPING),
    'senescence_stress_signature': score(SENESCENCE),
    'replicate_centered_scores': replicate_scores.to_dict(orient='records'),
    'n_selected_genes_with_min_probe_bh_q_lt_0_05': int((gene_table.min_probe_bh_q < 0.05).sum()),
    'top_significant_or_largest': gene_table.head(20).to_dict(orient='records'),
    'most_downregulated': gene_table.sort_values('log2fc_braf_minus_control').head(20).to_dict(orient='records'),
}
with open(OUT/'summary.json','w') as handle:
    json.dump(summary, handle, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x)
print(json.dumps(summary, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x))

fig, ax = plt.subplots(figsize=(8,4))
plot_genes = [g for g in SIGNATURE + ['CDKN1A','SERPINE1','TIMP1'] if g in effect.index]
colors = ['#d1495b' if effect[g] > 0 else '#30638e' for g in plot_genes]
ax.bar(plot_genes, [effect[g] for g in plot_genes], color=colors)
ax.axhline(0, color='black', linewidth=.8)
ax.set_ylabel('log2FC BRAF V600E − GFP control')
ax.set_title('E-GEOD-13827: primary melanocyte perturbation')
ax.tick_params(axis='x', rotation=55)
fig.tight_layout()
fig.savefig(OUT/'BRAF_V600E_melanocyte_response.png', dpi=180, bbox_inches='tight')
plt.close(fig)
