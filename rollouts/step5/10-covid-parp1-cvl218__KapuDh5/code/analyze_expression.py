import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from analysis.extract_expression import MODULES

ROOT = Path('analysis/intermediate')
OUT = Path('analysis/results')
OUT.mkdir(parents=True, exist_ok=True)
RNG_SEED = 20261210
PRIMARY_MODULES = [
    'parp1_machinery', 'parthanatos_associated', 'regulated_cell_death',
    'antiviral_interferon', 'inflammation', 'ifn_gamma',
]
CONTROL_MODULES = {
    'housekeeping_control': ['ACTB', 'GAPDH', 'B2M', 'RPLP0', 'PPIA', 'HPRT1'],
    'cell_cycle_control': ['MKI67', 'TOP2A', 'PCNA'],
}
ALL_MODULES = {**MODULES, **CONTROL_MODULES}
KEY_GENES = [
    'PARP1', 'PARP2', 'PARG', 'ADPRH', 'NAMPT', 'AIFM1', 'MIF', 'FEN1', 'APEX1',
    'RIPK1', 'RIPK3', 'MLKL', 'CASP3', 'BAX', 'GSDMD', 'HMGB1', 'ISG15', 'MX1',
    'OAS1', 'IFIT1', 'IRF7', 'TNF', 'IL6', 'IL1B', 'CXCL10', 'NLRP3', 'IFNG',
]


def load_dataset(name):
    folder = ROOT / name
    logcpm = np.load(folder / 'pseudobulk_logcpm.npy')
    counts = np.load(folder / 'pseudobulk_counts.npy')
    genes = np.load(folder / 'gene_symbols.npy').astype(str)
    meta = pd.read_csv(folder / 'pseudobulk_metadata.csv', keep_default_na=False)
    return logcpm, counts, genes, meta


def gene_index(genes):
    result = {}
    for index, gene in enumerate(genes):
        result.setdefault(gene, index)
    return result


def module_frame(logcpm, genes, modules=ALL_MODULES):
    indices = gene_index(genes)
    result = pd.DataFrame(index=np.arange(logcpm.shape[0]))
    for module, members in modules.items():
        cols = [indices[gene] for gene in members if gene in indices]
        result[module] = logcpm[:, cols].mean(axis=1) if cols else np.nan
    return result


def gene_frame(logcpm, genes, members=KEY_GENES):
    indices = gene_index(genes)
    cols = [indices[gene] for gene in members if gene in indices]
    return pd.DataFrame(logcpm[:, cols], columns=[genes[index] for index in cols])


def cliffs_delta(x, y):
    x = np.asarray(x)
    y = np.asarray(y)
    return float((np.sum(x[:, None] > y[None, :]) - np.sum(x[:, None] < y[None, :])) / (len(x) * len(y)))


def mean_permutation_p(x, y, permutations, rng):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    combined = np.concatenate([x, y])
    n_x = len(x)
    n_y = len(y)
    if permutations is None:
        permutations = np.zeros((10000, len(combined)), dtype=np.float32)
        for row in range(permutations.shape[0]):
            permutations[row, rng.choice(len(combined), n_x, replace=False)] = 1
    null = permutations @ combined / n_x - (1 - permutations) @ combined / n_y
    observed = x.mean() - y.mean()
    return float((1 + np.sum(np.abs(null) >= abs(observed) - 1e-12)) / (len(null) + 1))


def bootstrap_mean_diff(x, y, rng, repetitions=5000):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    x_samples = x[rng.integers(0, len(x), size=(repetitions, len(x)))].mean(axis=1)
    y_samples = y[rng.integers(0, len(y), size=(repetitions, len(y)))].mean(axis=1)
    return np.quantile(x_samples - y_samples, [0.025, 0.975]).tolist()


def compare_groups(frame, meta, group_column, group_a, group_b, cell_column, min_donors=3, min_cells=30, permutation_reps=10000, modules_only=False):
    rows = []
    rng = np.random.default_rng(RNG_SEED)
    for cell_type, cell_meta in meta.groupby(cell_column):
        a_meta = cell_meta[cell_meta[group_column] == group_a]
        b_meta = cell_meta[cell_meta[group_column] == group_b]
        if a_meta['donor_id'].nunique() < min_donors or b_meta['donor_id'].nunique() < min_donors:
            continue
        if a_meta['n_cells'].sum() < min_cells or b_meta['n_cells'].sum() < min_cells:
            continue
        a_indices = a_meta.index.to_numpy()
        b_indices = b_meta.index.to_numpy()
        combined = np.concatenate([a_indices, b_indices])
        permutations = np.zeros((permutation_reps, len(combined)), dtype=np.float32)
        for row in range(permutation_reps):
            permutations[row, rng.choice(len(combined), len(a_indices), replace=False)] = 1
        for feature in frame.columns:
            a = frame.loc[a_indices, feature].to_numpy(dtype=float)
            b = frame.loc[b_indices, feature].to_numpy(dtype=float)
            if not np.isfinite(np.concatenate([a, b])).all() or np.nanstd(np.concatenate([a, b])) == 0:
                continue
            p_wilcoxon = stats.mannwhitneyu(a, b, alternative='two-sided', method='auto').pvalue
            p_perm = mean_permutation_p(a, b, permutations, rng)
            ci = bootstrap_mean_diff(a, b, rng)
            rows.append({
                'cell_type': cell_type,
                'feature': feature,
                'n_a': len(a),
                'n_b': len(b),
                'cells_a': int(a_meta['n_cells'].sum()),
                'cells_b': int(b_meta['n_cells'].sum()),
                'mean_a': float(np.mean(a)),
                'mean_b': float(np.mean(b)),
                'median_a': float(np.median(a)),
                'median_b': float(np.median(b)),
                'mean_difference_a_minus_b': float(np.mean(a) - np.mean(b)),
                'bootstrap_95ci_low': ci[0],
                'bootstrap_95ci_high': ci[1],
                'cliffs_delta': cliffs_delta(a, b),
                'p_wilcoxon': float(p_wilcoxon),
                'p_permutation': p_perm,
            })
    result = pd.DataFrame(rows)
    if len(result):
        result['q_wilcoxon'] = multipletests(result['p_wilcoxon'], method='fdr_bh')[1]
        result['q_permutation'] = multipletests(result['p_permutation'], method='fdr_bh')[1]
    return result


def expression_matched_null(logcpm, genes, meta, group_column, group_a, group_b, cell_column, module_members, repetitions=1000):
    indices = gene_index(genes)
    rng = np.random.default_rng(RNG_SEED + 77)
    rows = []
    for cell_type, cell_meta in meta.groupby(cell_column):
        a_idx = cell_meta[cell_meta[group_column] == group_a].index.to_numpy()
        b_idx = cell_meta[cell_meta[group_column] == group_b].index.to_numpy()
        if len(a_idx) < 3 or len(b_idx) < 3:
            continue
        values = logcpm[np.concatenate([a_idx, b_idx])]
        means = values.mean(axis=0)
        eligible = np.where((means > 0.1) & (values.std(axis=0) > 0))[0]
        for module, members in module_members.items():
            member_idx = [indices[gene] for gene in members if gene in indices]
            if not member_idx:
                continue
            observed = values[:, member_idx].mean(axis=1)
            observed_diff = observed[:len(a_idx)].mean() - observed[len(a_idx):].mean()
            candidates = []
            for gene_idx in member_idx:
                pool = eligible[eligible != gene_idx]
                nearest = pool[np.argsort(np.abs(means[pool] - means[gene_idx]))[:100]]
                candidates.append(nearest)
            min_len = min(len(pool) for pool in candidates)
            if min_len == 0:
                continue
            draws = np.column_stack([
                pool[rng.integers(0, len(pool), size=repetitions)] for pool in candidates
            ])
            null_scores = values[:, draws].mean(axis=2)
            null_diff = null_scores[:len(a_idx)].mean(axis=0) - null_scores[len(a_idx):].mean(axis=0)
            p_null = float((1 + np.sum(np.abs(null_diff) >= abs(observed_diff) - 1e-12)) / (repetitions + 1))
            rows.append({'cell_type': cell_type, 'feature': module, 'observed_mean_difference': float(observed_diff), 'p_expression_matched_null': p_null, 'n_genes': len(member_idx), 'n_null': repetitions})
    result = pd.DataFrame(rows)
    if len(result):
        result['q_expression_matched_null'] = multipletests(result['p_expression_matched_null'], method='fdr_bh')[1]
    return result


def severity_tests(frame, meta, cell_column, severity_column='who_max', min_donors=10, permutation_reps=10000, modules_only=False):
    rows = []
    rng = np.random.default_rng(RNG_SEED + 101)
    for cell_type, cell_meta in meta.groupby(cell_column):
        cell_meta = cell_meta[cell_meta['disease'] == 'COVID-19'].copy()
        cell_meta[severity_column] = pd.to_numeric(cell_meta[severity_column], errors='coerce')
        cell_meta = cell_meta.dropna(subset=[severity_column])
        if len(cell_meta) < min_donors or cell_meta[severity_column].nunique() < 2:
            continue
        x = cell_meta[severity_column].to_numpy(dtype=float)
        permutations = np.argsort(np.random.default_rng(RNG_SEED + 999).random((permutation_reps, len(x))), axis=1)
        rank_x = stats.rankdata(x)
        rank_x = rank_x - rank_x.mean()
        for feature in frame.columns:
            y = frame.loc[cell_meta.index, feature].to_numpy(dtype=float)
            if not np.isfinite(y).all() or np.std(y) == 0:
                continue
            rho = stats.spearmanr(x, y).statistic
            rank_y_perm = stats.rankdata(y[permutations], axis=1)
            rank_y_perm = rank_y_perm - rank_y_perm.mean(axis=1, keepdims=True)
            null_rho = (rank_y_perm @ rank_x) / np.sqrt(np.sum(rank_x ** 2) * np.sum(rank_y_perm ** 2, axis=1))
            p_perm = float((1 + np.sum(np.abs(null_rho) >= abs(rho) - 1e-12)) / (permutation_reps + 1))
            rows.append({
                'cell_type': cell_type,
                'feature': feature,
                'n_donors': len(cell_meta),
                'severity_values': '|'.join(str(int(value)) if float(value).is_integer() else str(value) for value in sorted(cell_meta[severity_column].unique())),
                'spearman_rho': float(rho),
                'p_permutation': p_perm,
            })
    result = pd.DataFrame(rows)
    if len(result):
        result['q_permutation'] = multipletests(result['p_permutation'], method='fdr_bh')[1]
    return result


def add_q(result):
    if len(result):
        result['q_wilcoxon'] = multipletests(result['p_wilcoxon'], method='fdr_bh')[1]
    return result


def analyze_lethal():
    logcpm, counts, genes, meta = load_dataset('lethal_lung')
    modules = module_frame(logcpm, genes)
    genes_frame = gene_frame(logcpm, genes)
    result = compare_groups(modules, meta, 'disease', 'COVID-19', 'normal', 'cell_type_intermediate')
    result.to_csv(OUT / 'lethal_module_effects.csv', index=False)
    null = expression_matched_null(logcpm, genes, meta, 'disease', 'COVID-19', 'normal', 'cell_type_intermediate', {key: ALL_MODULES[key] for key in PRIMARY_MODULES})
    null.to_csv(OUT / 'lethal_module_expression_matched_null.csv', index=False)
    gene_result = compare_groups(genes_frame, meta, 'disease', 'COVID-19', 'normal', 'cell_type_intermediate')
    gene_result.to_csv(OUT / 'lethal_gene_effects.csv', index=False)
    covid_meta = meta[meta['disease'] == 'COVID-19'].copy()
    covid_meta['interval_death_symptoms_onset_days'] = pd.to_numeric(covid_meta['interval_death_symptoms_onset_days'], errors='coerce')
    severity = severity_tests(modules, covid_meta, 'cell_type_intermediate', severity_column='interval_death_symptoms_onset_days', min_donors=10)
    severity.to_csv(OUT / 'lethal_onset_to_death_correlations.csv', index=False)
    return result, null, gene_result, severity


def analyze_pbmc():
    logcpm, counts, genes, meta = load_dataset('pbmc_severity')
    modules = module_frame(logcpm, genes)
    genes_frame = gene_frame(logcpm, genes)
    severity = severity_tests(modules, meta, 'cell_type')
    severity.to_csv(OUT / 'pbmc_severity_module_correlations.csv', index=False)
    gene_severity = severity_tests(genes_frame, meta, 'cell_type')
    gene_severity.to_csv(OUT / 'pbmc_severity_gene_correlations.csv', index=False)
    return severity, gene_severity


def analyze_infection():
    logcpm, counts, genes, meta = load_dataset('infection_lung')
    modules = module_frame(logcpm, genes)
    genes_frame = gene_frame(logcpm, genes)
    rows = []
    for cell_type, cell_meta in meta.groupby('cell_type'):
        mock = cell_meta[cell_meta['virus_strain'] == 'Mock']
        wa1 = cell_meta[cell_meta['virus_strain'] == 'WA1']
        if len(mock) == 0 or len(wa1) == 0 or mock['n_cells'].sum() < 20 or wa1['n_cells'].sum() < 20:
            continue
        for feature in modules.columns:
            a = modules.loc[wa1.index, feature].to_numpy(dtype=float)
            b = modules.loc[mock.index, feature].to_numpy(dtype=float)
            if np.isfinite(np.concatenate([a, b])).all():
                rows.append({'cell_type': cell_type, 'feature': feature, 'n_mock_cells': int(mock['n_cells'].sum()), 'n_wa1_cells': int(wa1['n_cells'].sum()), 'mock_score': float(b[0]), 'wa1_score': float(a[0]), 'wa1_minus_mock': float(a[0] - b[0])})
    module_result = pd.DataFrame(rows)
    module_result.to_csv(OUT / 'infection_module_effects.csv', index=False)
    gene_rows = []
    for cell_type, cell_meta in meta.groupby('cell_type'):
        mock = cell_meta[cell_meta['virus_strain'] == 'Mock']
        wa1 = cell_meta[cell_meta['virus_strain'] == 'WA1']
        if len(mock) == 0 or len(wa1) == 0 or mock['n_cells'].sum() < 20 or wa1['n_cells'].sum() < 20:
            continue
        for feature in genes_frame.columns:
            a = genes_frame.loc[wa1.index, feature].to_numpy(dtype=float)
            b = genes_frame.loc[mock.index, feature].to_numpy(dtype=float)
            gene_rows.append({'cell_type': cell_type, 'feature': feature, 'n_mock_cells': int(mock['n_cells'].sum()), 'n_wa1_cells': int(wa1['n_cells'].sum()), 'mock_logcpm': float(b[0]), 'wa1_logcpm': float(a[0]), 'wa1_minus_mock_logcpm': float(a[0] - b[0])})
    pd.DataFrame(gene_rows).to_csv(OUT / 'infection_gene_effects.csv', index=False)
    folder = ROOT / 'infection_lung'
    selected = np.load(folder / 'selected_cell_log_expression.npz')
    cell_expression = selected['expression']
    cell_genes = selected['genes'].astype(str)
    obs = pd.read_csv(folder / 'cell_metadata.csv.gz', keep_default_na=False)
    cell_modules = module_frame(cell_expression, cell_genes)
    obs['viral_umis'] = pd.to_numeric(obs['total viral UMIs'], errors='coerce')
    correlation_rows = []
    wa1_mask = obs['virus_strain'].astype(str) == 'WA1'
    for cell_type, cell_obs in obs[wa1_mask].groupby('cell_type'):
        if len(cell_obs) < 50 or (cell_obs['viral_umis'] > 0).sum() < 20:
            continue
        indices = cell_obs.index.to_numpy()
        viral = np.log1p(cell_obs['viral_umis'].to_numpy(dtype=float))
        for feature in PRIMARY_MODULES:
            score = cell_modules.loc[indices, feature].to_numpy(dtype=float)
            if np.std(score) == 0:
                continue
            rho = stats.spearmanr(viral, score).statistic
            correlation_rows.append({'cell_type': cell_type, 'feature': feature, 'n_cells': len(indices), 'n_viral_positive': int((cell_obs['viral_umis'] > 0).sum()), 'spearman_rho_log1p_viral_umis': float(rho)})
    pd.DataFrame(correlation_rows).to_csv(OUT / 'infection_viral_load_correlations.csv', index=False)
    return module_result, pd.DataFrame(correlation_rows)


def convergence_summary(lethal, pbmc, infection):
    rows = []
    for module in PRIMARY_MODULES:
        l = lethal[(lethal['feature'] == module) & (lethal['q_permutation'] < 0.05)]
        p = pbmc[(pbmc['feature'] == module) & (pbmc['q_permutation'] < 0.05)]
        i = infection[infection['feature'] == module]
        rows.append({
            'module': module,
            'lethal_significant_cell_types': len(l),
            'lethal_positive': int((l['mean_difference_a_minus_b'] > 0).sum()),
            'lethal_negative': int((l['mean_difference_a_minus_b'] < 0).sum()),
            'pbmc_severity_significant_cell_types': len(p),
            'pbmc_severity_positive': int((p['spearman_rho'] > 0).sum()),
            'pbmc_severity_negative': int((p['spearman_rho'] < 0).sum()),
            'infection_cell_types_tested': len(i),
            'infection_positive': int((i['wa1_minus_mock'] > 0).sum()),
            'infection_negative': int((i['wa1_minus_mock'] < 0).sum()),
            'infection_median_effect': float(i['wa1_minus_mock'].median()) if len(i) else np.nan,
        })
    result = pd.DataFrame(rows)
    result.to_csv(OUT / 'convergence_summary.csv', index=False)
    return result


def main():
    lethal, null, lethal_genes, lethal_severity = analyze_lethal()
    pbmc, pbmc_genes = analyze_pbmc()
    infection, infection_corr = analyze_infection()
    convergence = convergence_summary(lethal, pbmc, infection)
    summary = {
        'random_seed': RNG_SEED,
        'primary_modules': PRIMARY_MODULES,
        'control_modules': CONTROL_MODULES,
        'lethal': {
            'donors_covid': 20,
            'donors_normal': 7,
            'module_tests': len(lethal),
            'significant_q005': int((lethal['q_permutation'] < 0.05).sum()),
            'expression_matched_null_tests': len(null),
            'expression_matched_null_significant_q005': int((null['q_expression_matched_null'] < 0.05).sum()) if len(null) else 0,
        },
        'pbmc_severity': {
            'covid_donors': 14,
            'normal_donors': 1,
            'module_tests': len(pbmc),
            'significant_q005': int((pbmc['q_permutation'] < 0.05).sum()),
        },
        'infection': {
            'donors': 1,
            'mock_cells': 3752,
            'wa1_cells': 6024,
            'module_contrasts': len(infection),
            'viral_load_correlations': len(infection_corr),
        },
    }
    (OUT / 'analysis_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    print('\nConvergence:')
    print(convergence.to_string(index=False))
    print('\nTop lethal module effects:')
    print(lethal.sort_values('q_permutation').head(20)[['cell_type', 'feature', 'mean_difference_a_minus_b', 'bootstrap_95ci_low', 'bootstrap_95ci_high', 'q_permutation', 'q_expression_matched_null'] if 'q_expression_matched_null' in lethal else ['cell_type', 'feature', 'mean_difference_a_minus_b', 'bootstrap_95ci_low', 'bootstrap_95ci_high', 'q_permutation']].to_string(index=False))
    print('\nTop PBMC severity correlations:')
    print(pbmc.sort_values('q_permutation').head(20).to_string(index=False))
    print('\nInfection module effects:')
    print(infection.sort_values(['cell_type', 'feature']).to_string(index=False))


if __name__ == '__main__':
    main()
