from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib.pyplot as plt

ROOT = Path('/app')
OUT = ROOT / 'analysis/melanocyte46801_results'
OUT.mkdir(parents=True, exist_ok=True)
SIGNATURE = ['DUSP4','DUSP5','DUSP6','SPRY2','SPRY4','ETV4','ETV5','CCND1','MYC','PHLDA1','ERRFI1','TFAP2A']
HOUSEKEEPING = ['ACTB','GAPDH','HPRT1','TBP']
SENESCENCE = ['CDKN1A','CDKN2A','TP53','RB1','PTEN','SERPINE1','TIMP1']
WNT_TARGETS = ['CCND1','MYC']

folder = ROOT / 'data/E-GEOD-46801/extracted'
sdrf = pd.read_csv(ROOT / 'data/E-GEOD-46801/E-GEOD-46801.sdrf.txt', sep='\t')
sdrf['sample'] = sdrf['Source Name'].str.split().str[0]
sdrf['treatment'] = sdrf['Factor Value [treatment]']
sdrf['replicate'] = sdrf['Comment [Sample_title]'].str.extract(r'(\d+)$')[0]
frames = []
for _, row in sdrf.iterrows():
    frame = pd.read_csv(folder / f"{row['sample']}_sample_table.txt", sep='\t')
    frame['sample'] = row['sample']
    frames.append(frame)
long = pd.concat(frames, ignore_index=True)
matrix = long.pivot_table(index='ID_REF', columns='sample', values='VALUE', aggfunc='mean')
matrix.index = matrix.index.astype(str)
mapping = pd.read_csv(ROOT / 'analysis/hgu133plus2_signature_biomart.tsv', sep='\t', header=None, names=['probe','gene'])
mapping['probe'] = mapping.probe.astype(str).str.replace(r'\.0$', '', regex=True)
mapping = mapping[mapping.gene.notna() & mapping.probe.ne('nan')].drop_duplicates()
mapped = matrix.join(mapping.set_index('probe'), how='inner')
gene_matrix = mapped.groupby('gene')[sdrf['sample'].tolist()].mean()

def compare(treatment, control):
    treated = sdrf.loc[sdrf.treatment == treatment, 'sample'].tolist()
    controls = sdrf.loc[sdrf.treatment == control, 'sample'].tolist()
    probe_pair_effects = []
    for rep in ['1','2','3']:
        t = sdrf.loc[(sdrf.treatment == treatment) & (sdrf.replicate == rep), 'sample'].iloc[0]
        c = sdrf.loc[(sdrf.treatment == control) & (sdrf.replicate == rep), 'sample'].iloc[0]
        probe_pair_effects.append(matrix[t] - matrix[c])
    probe_pair_effects = pd.concat(probe_pair_effects, axis=1)
    probe_pair_effects.columns = ['rep1','rep2','rep3']
    probe_effect = probe_pair_effects.mean(axis=1)
    probe_tstat, probe_pvalue = stats.ttest_rel(matrix[treated], matrix[controls], axis=1)
    probe_pvalue = pd.Series(probe_pvalue, index=matrix.index)
    probe_qvalue = pd.Series(multipletests(probe_pvalue.fillna(1), method='fdr_bh')[1], index=matrix.index)
    probe_table = pd.DataFrame({
        'probe': matrix.index,
        'mean_log2fc': probe_effect.values,
        'rep1_log2fc': probe_pair_effects['rep1'].values,
        'rep2_log2fc': probe_pair_effects['rep2'].values,
        'rep3_log2fc': probe_pair_effects['rep3'].values,
        't_paired': probe_tstat,
        'p_paired': probe_pvalue.values,
        'bh_q': probe_qvalue.values,
    })
    mapped_probes = probe_table.set_index('probe').join(mapping.set_index('probe'), how='inner')
    gene_rows = []
    for gene, frame in mapped_probes.groupby('gene'):
        gene_rows.append({
            'gene': gene,
            'mean_log2fc': frame.mean_log2fc.mean(),
            'n_probes': len(frame),
            'min_probe_p': frame.p_paired.min(),
            'min_probe_bh_q': frame.bh_q.min(),
            'median_probe_log2fc': frame.mean_log2fc.median(),
        })
    table = pd.DataFrame(gene_rows).sort_values('min_probe_p')
    return table, probe_table, probe_pair_effects

def score(gene_effect, genes, probe_effect):
    values = gene_effect.reindex(genes).dropna()
    return {'n_genes_detected': int(len(values)), 'mean_log2fc': float(values.mean()), 'genome_median_log2fc': float(probe_effect.median()), 'centered_score': float(values.mean()-probe_effect.median()), 'median_log2fc': float(values.median())}

def perm_p(probe_effect, gene_effect, genes, positive=True, reps=10000):
    values = probe_effect.dropna().to_numpy()
    observed = score(gene_effect, genes, probe_effect)['centered_score']
    rng = np.random.default_rng(20261210)
    draws = np.empty(reps)
    for i in range(reps):
        selected = rng.choice(values, len(genes), replace=False)
        draws[i] = selected.mean() - np.median(values)
    return float((np.sum(draws >= observed)+1)/(reps+1) if positive else (np.sum(draws <= observed)+1)/(reps+1))

results = {}
for name, treatment, control in [('BRAF_vs_empty_vector','Braf activated','empty vector'),('BRAF_vs_uninfected','Braf activated','untreated'),('empty_vector_vs_uninfected','empty vector','untreated')]:
    table, probe_table, pair_effects = compare(treatment, control)
    table.to_csv(OUT / f'{name}_gene_effects.tsv', sep='\t', index=False)
    probe_table.to_csv(OUT / f'{name}_probe_effects.tsv', sep='\t', index=False)
    gene_effect = table.set_index('gene')['mean_log2fc']
    probe_effect = probe_table.set_index('probe')['mean_log2fc']
    results[name] = {
        'n_pairs': 3,
        'mapk_feedback_signature': score(gene_effect, SIGNATURE, probe_effect),
        'mapk_signature_permutation_p_positive': perm_p(probe_effect, gene_effect, SIGNATURE, True),
        'senescence_stress_signature': score(gene_effect, SENESCENCE, probe_effect),
        'senescence_permutation_p_positive': perm_p(probe_effect, gene_effect, SENESCENCE, True),
        'wnt_target_signature': score(gene_effect, WNT_TARGETS, probe_effect),
        'housekeeping_signature': score(gene_effect, HOUSEKEEPING, probe_effect),
        'n_selected_genes_with_min_probe_bh_q_lt_0_05': int((table.min_probe_bh_q < 0.05).sum()),
        'top_upregulated': table.head(15).to_dict(orient='records'),
        'top_downregulated': table.tail(15).sort_values('mean_log2fc').to_dict(orient='records'),
    }
    if name == 'BRAF_vs_empty_vector':
        selected = [g for g in SIGNATURE + ['CDKN1A','CDKN2A','SERPINE1','TIMP1'] if g in table.gene.values]
        plot = table.set_index('gene').loc[selected]
        fig, ax = plt.subplots(figsize=(10,4))
        colors = ['#d1495b' if x > 0 else '#30638e' for x in plot.mean_log2fc]
        ax.bar(selected, plot.mean_log2fc, color=colors)
        ax.axhline(0, color='black', linewidth=.8)
        ax.set_ylabel('log2FC BRAF V600E − empty vector')
        ax.set_title('E-GEOD-46801: three paired melanocyte replicates')
        ax.tick_params(axis='x', rotation=55)
        fig.tight_layout()
        fig.savefig(OUT/'BRAF_V600E_melanocyte_response.png', dpi=180, bbox_inches='tight')
        plt.close(fig)

with open(OUT/'summary.json','w') as handle:
    json.dump(results, handle, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x)
print(json.dumps(results, indent=2, default=lambda x: float(x) if isinstance(x,(np.floating,np.integer)) else x))
