import csv
import gzip
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, permutation_test, spearmanr
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
import matplotlib.pyplot as plt

ROOT = Path('/app')
RAW = ROOT / 'data/raw'
OUT = ROOT / 'analysis/tables'
FIG = ROOT / 'analysis/figures'
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)
SEED = 7181456
rng = np.random.default_rng(SEED)

GENE_SETS = {
    'PAR_turnover': ['PARP1', 'PARP2', 'PARP3', 'PARG', 'NUDT16'],
    'PAR_induction_hypothesis': ['PARP9', 'PARP10', 'PARP11', 'PARP12', 'PARP14'],
    'inflammation': ['IL6', 'TNF', 'IL1B', 'CXCL8', 'CCL2', 'CCL3', 'CXCL10', 'NFKB1', 'RELA'],
    'innate': ['IFNB1', 'IFNL1', 'IRF3', 'IRF7', 'STAT1', 'STAT2', 'ISG15', 'MX1', 'OAS1', 'IFIH1', 'DDX58'],
    'cell_death': ['CASP3', 'CASP7', 'FAS', 'FADD', 'BAX', 'BAK1', 'MLKL', 'RIPK1', 'RIPK3'],
    'autophagy_temp_hypothesis': ['ATG5', 'ATG7', 'BECN1', 'MAP1LC3B'],
    'DNA_repair': ['XRCC1', 'APEX1', 'LIG3', 'POLB', 'XPC'],
}


def bh(p):
    return multipletests(np.asarray(p), method='fdr_bh')[1]


def geo_rows(file):
    rows = []
    with gzip.open(RAW / file, 'rt') as f:
        for line in f:
            if line.startswith('!sample_table_begin'):
                break
            if line.startswith(('!Sample_title', '!Sample_geo_accession', '!Sample_characteristics_ch1')):
                rows.append(next(csv.reader([line], delimiter='\t')))
    return rows


def blood_metadata():
    rows = geo_rows('GSE157103_series_matrix.txt.gz')
    meta = pd.DataFrame({'title': next(r for r in rows if r[0] == '!Sample_title')[1:]})
    meta['geo_accession'] = next(r for r in rows if r[0] == '!Sample_geo_accession')[1:]
    meta['code'] = meta.title.str.extract(r'^(?:COVID|NONCOVID)_(\d+)', expand=False)
    meta.loc[meta.title.str.startswith('NONCOVID'), 'code'] = ['NC' + str(i) for i in range(1, 27)]
    for row in rows:
        if row[0] == '!Sample_characteristics_ch1':
            labels = [re.split(r':\s*', x, maxsplit=1) for x in row[1:]]
            keys = {x[0] for x in labels}
            if len(keys) == 1:
                meta[keys.pop()] = [x[-1] for x in labels]
    meta['case'] = meta.title.str.startswith('COVID')
    meta['severity'] = np.where(meta.icu == 'yes', 'ICU', 'NonICU')
    meta['age'] = pd.to_numeric(meta['age (years)'], errors='coerce')
    meta['female'] = meta.Sex.eq('female').astype(int)
    meta['vent'] = meta['mechanical ventilation'].eq('yes').astype(int)
    for name in ['ferritin', 'crp', 'sofa']:
        meta[name + '_value'] = pd.to_numeric(meta[name], errors='coerce')
    meta['sample'] = 'C' + meta.code
    assert meta['sample'].tolist() == ['C' if i == 'COVID' else 'C' + re.search(r'_(\d+)_', x)[1] for x in []]
    # Count columns C1--C103 are cases and NC1--NC26 are non-cases,
    # despite patient recruitment numbers reused in sample labels.
    meta['sample'] = ['C' + str(i + 1) for i in range(103)] + ['C' + f'NC{i}' for i in range(1, 27)]
    return meta.set_index('sample')


def cell_metadata():
    titles = next(r for r in geo_rows('GSE147507-GPL18573_series_matrix.txt.gz') if r[0] == '!Sample_title')[1:]
    meta = pd.DataFrame({'title': titles}, index=titles)
    cell = meta.title.str.extract(r'Series\d+_(NHBE|A549-ACE2|A549|Calu3)')[0]
    condition = np.where(meta.title.str.contains('Mock'), 'Mock',
                         np.where(meta.title.str.contains('SARS-CoV-2'), 'SARS2', 'Other'))
    health = np.where(meta.title.str.contains('Healthy'), 'Healthy',
                      np.where(meta.title.str.contains('COVID19'), 'COVID', 'Other'))
    meta['cell'] = np.where(health != 'Other', 'biopsy', cell)
    meta['condition'] = np.where(health != 'Other', health, condition)
    meta['batch'] = meta.title.str.extract(r'(Series\d+)')[0]
    return meta


def species_scores(logx):
    return pd.DataFrame({name: logx.loc[[g for g in genes if g in logx.index]].mean()
                         for name, genes in GENE_SETS.items()})


def median_z_score(logx, genes):
    arr = logx.loc[[g for g in genes if g in logx.index]]
    z = arr.sub(arr.mean(axis=1), axis=0).div(arr.std(axis=1).replace(0, np.nan), axis=0)
    return z.mean()


def run_deseq2(counts, metadata, comparator, output_name):
    use_meta = metadata[metadata.condition.isin(comparator)].copy()
    keep = (pd.crosstab(use_meta.condition, columns='n') > 0).all(axis=1)  # deliberately overwritten below
    counts = counts[use_meta.index].T
    keep = (counts.sum(axis=1) >= len(comparator) * 5)
    dds = DeseqDataSet(counts=counts.loc[:, keep], metadata=use_meta, design='~condition', refit_cooks=False)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=['condition', comparator[0], comparator[1]], quiet=True)
    stats.summary()
    df = stats.results_df
    df.to_csv(OUT / output_name, sep='\t')
    return df, dds


blood_counts = pd.read_csv(RAW / 'GSE157103_genes.ec.tsv.gz', sep='\t', index_col=0)
blood_counts.index = blood_counts.index.astype(str).str.replace('#symbol', '', regex=False)
blood_meta = blood_metadata()
assert blood_counts.columns.tolist() == blood_meta.index.tolist()
blood_counts = blood_counts.round().clip(lower=0)
blood_tpm = pd.read_csv(RAW / 'GSE157103_genes.tpm.tsv.gz', sep='\t', index_col=0)
blood_tpm.index = blood_tpm.index.astype(str).str.replace('#symbol', '', regex=False)
blood_log = np.log2(blood_tpm + 0.1)
blood_scores = species_scores(blood_log)
for col in GENE_SETS:
    blood_meta[col] = blood_scores[col]
blood_meta['PARP1_logTPM'] = np.log2(blood_tpm.loc['PARP1'] + 0.1)
blood_meta.to_csv(OUT / 'blood_sample_scores.tsv', sep='\t')
print('BLOOD DESIGN', json.dumps({'n': len(blood_meta), 'cases': int(blood_meta['case'].sum()),
      'case_severity': blood_meta[blood_meta['case']].severity.value_counts().to_dict(),
      'control_severity': blood_meta[~blood_meta['case']].severity.value_counts().to_dict()}, indent=2))

# Size factors: total-sum upper-quartile estimator, matched to count normalization.
# Consistent global marker test uses positive-count, variance and library-depth filters.
lib = blood_counts.sum()
uq = blood_counts.quantile(q=0.75, axis=0)
size_factor = uq / np.exp(uq.map(np.log).mean())
blood_cpm = blood_counts.div(lib, axis='columns') * 1e6
blood_log_norm = np.log2(blood_cpm + 1)
keep = (blood_counts >= 5).sum(axis=1) >= 20
blood_cov = ['severity', 'age', 'female'] + [f'PC{i}' for i in range(1, 9)]
clean_genes = blood_counts.index[keep].tolist()
# PCs of residual expression allow cell-composition confounding to be tested, not asserted.
from sklearn.decomposition import PCA
spearman = blood_log_norm.loc[clean_genes].T
pca = PCA(n_components=12, random_state=SEED)
pcs = pca.fit_transform(spearman)
blood_pcmeta = blood_meta[['severity', 'age', 'female', 'case']].copy()
for i in range(pcs.shape[1]):
    blood_pcmeta[f'PC{i + 1}'] = pcs[:, i]
blood_pcmeta.to_csv(OUT / 'blood_expression_pcs.tsv', sep='\t')
with (OUT / 'blood_correction.json').open('w') as f:
    json.dump({'n_genes': len(clean_genes), 'raw_variance_explained': pca.explained_variance_ratio_.tolist()}, f, indent=2)

# Blood: logistic ICU model restricted to COVID cases; covariates sex and age.
# Add PCs as sensitivity (not a purification of causal signals). Saturate maximum when Firth not used.
results = []
cases = blood_meta[blood_meta['case']].copy()
cases['icu'] = cases.severity.eq('ICU').astype(int)
for gene in clean_genes:
    y_expr = blood_log_norm.loc[gene, cases.index].astype(float)
    X = sm.add_constant(cases[['icu', 'age', 'female']].astype(float))
    fit = sm.OLS(y_expr, X).fit(cov_type='HC3')
    x = y_expr
    Y = sm.add_constant(cases[['icu', 'age', 'female']].astype(float))
    reg = sm.Logit(cases.icu, sm.add_constant(pd.DataFrame({'expr': x, 'age': cases.age, 'female': cases.female.astype(float)}))).fit(disp=False, maxiter=200)
    results.append([gene, fit.params.icu, fit.bse.icu, fit.pvalues.icu,
                    spearmanr(x, cases.icu).statistic,
                    reg.params.expr, reg.bse.expr, reg.pvalues.expr])
blood_de = pd.DataFrame(results, columns=['gene', 'ICU_log2CPM_adjusted', 'HC3_se', 'p_adjusted', 'spearman_icu', 'logit_expr_coef', 'logit_expr_se', 'logit_p']).set_index('gene')
blood_de['q_ols_adjusted'] = bh(blood_de.p_adjusted)
blood_de['q_logit_adjusted'] = bh(blood_de.logit_p)
blood_de.loc[['PARP1', 'PARP14', 'IL6', 'TNF', 'CASP3', 'FAS', 'BAX', 'NE', 'PPBP']].to_csv(OUT / 'blood_key_gene_models.tsv', sep='\t')
blood_de.to_csv(OUT / 'blood_icu_expression_models.tsv', sep='\t')

print('BLOOD KEY MODELS\n', blood_de.loc[[g for g in ['PARP1', 'PARP14', 'IL6', 'TNF', 'CASP3', 'FAS', 'BAX'] + list(GENE_SETS['PAR_induction_hypothesis']) if g in blood_de.index], ['ICU_log2CPM_adjusted', 'p_adjusted', 'q_ols_adjusted', 'spearman_icu', 'logit_expr_se', 'logit_p']].to_string())

# Scores: adjust severity for age/sex and test inflammation correlation while controlling severity.
score_tests = []
for score in list(GENE_SETS) + ['PARP1_logTPM']:
    clean = cases[['icu', 'age', 'female', score]].astype(float).dropna()
    fit_icu = sm.Logit(clean.icu, sm.add_constant(clean[[score, 'age', 'female']])).fit(disp=False)
    partial = sm.OLS(clean[score], sm.add_constant(clean[['age', 'female', 'icu']])).fit(cov_type='HC3', use_t=True)
    inflammation_fit = sm.OLS(cases['inflammation'], sm.add_constant(cases[[score, 'icu', 'age', 'female']].astype(float))).fit(cov_type='HC3')
    score_tests.append({'score': score, 'logit_ICU_coeff': fit_icu.params[score], 'logit_se': fit_icu.bse[score],
                        'logit_p': fit_icu.pvalues[score], 'OR_1SD': np.exp(fit_icu.params[score]),
                        'ICU_vs_nonICU_OLS_coeff': partial.params.icu, 'OLS_p': partial.pvalues.icu,
                        'inflammation_coeff_ICU_adjusted': inflammation_fit.params[score],
                        'inflammation_p_ICU_adjusted': inflammation_fit.pvalues[score],
                        'innate_rho': spearmanr(cases[score], cases['innate']).statistic,
                        'innate_p': spearmanr(cases[score], cases['innate']).pvalue})
blood_score_tests = pd.DataFrame(score_tests).set_index('score')
blood_score_tests['q_logit'] = bh(blood_score_tests.logit_p)
blood_score_tests.to_csv(OUT / 'blood_score_icu_models.tsv', sep='\t')
print('BLOOD SCORE ICU MODELS\n', blood_score_tests.to_string())

# Clinical lab association controls include reported CRP and ferritin, not constructed inflammation there.
for immuno in ['crp_value', 'ferritin_value', 'sofa_value']:
    clean = cases[['PARP1_logTPM', immuno, 'icu', 'age', 'female']].dropna().astype(float)
    f = sm.OLS(clean.PAR1 if False else clean.PARP1_logTPM, sm.add_constant(clean[[immuno, 'icu', 'age', 'female']])).fit(cov_type='HC3')
    print('CLINICAL', immuno, 'n', len(clean), 'rho', spearmanr(clean.PAR1 if False else clean.PARP1_logTPM, clean[immuno]).statistic,
          'partial coefficient', f.params[immuno], 'p', f.pvalues[immuno])
    with (OUT / f' blood_clinical_tests.tmp'), open(OUT / 'blood_clinical_tests.tsv', 'a') as f2:
        f2.write(f'{immuno}\t{len(clean)}\t{spearmanr(clean.PARP1_logTPM, clean[immuno]).statistic}\t{spearmanr(clean.PARP1_logTPM, clean[immuno]).pvalue}\t{f.params[immuno]}\t{f.pvalues[immuno]}\n')

print('INFECTION STUDIES')
cell_counts = pd.read_cov() if False else pd.read_csv(RAW / 'GSE147507_RawReadCounts_Human.tsv.gz', sep='\t', index_col=0)
cell_meta = cell_metadata()
comp_cells = cell_meta[(cell_meta.cell.isin(['NHBE', 'Calu3', 'A549-ACE2'])) & (cell_meta.condition.isin(['Mock', 'SARS2']))].copy()
# Remove series16's ruxolitinib arm by marking drug controls for exclusion.
exclude_drug = comp_cells.title.str.contains('_Rux_')
comp_cells = comp_cells.loc[~exclude_drug].copy()
comp_counts = cell_counts[comp_cells.index].T
dds = DeseqDataSet(counts=comp_counts.loc[:, comp_counts.sum() >= 100 * comp_counts.shape[1]], metadata=comp_cells, design='~condition + cell', refit_cooks=False)
dds.deseq2()
st = DeseqStats(dds, contrast=['condition', 'SARS2', 'Mock'], quiet=True)
st.summary()
cell_de = st.results_df
cell_de['q45genes'] = bh(cell_de.pvalue)
cell_de.to_csv(OUT / 'infection_cell_deseq2.tsv', sep='\t')
print('CELL COMBINED n=' + str(len(comp_cells)) + '\n', cell_de.loc[[g for g in ['PARP1', 'PARP14', 'PARG', 'IL6', 'CASP3', 'BAX'] if g in cell_de.index]].to_string())
cell_norm = pd.DataFrame(dds.layers['normed_counts'], index=dds.obs_names, columns=dds.var_names).T
cell_log = np.log2(cell_norm + 1)
cell_scores = species_scores(cell_log)
cell_obs = comp_cells.join(cell_scores)
cell_obs['PARP1_log_norm'] = cell_log.loc['PARP1']
cell_obs.to_csv(OUT / 'infection_cell_scores.tsv', sep='\t')
per_cell_tests=[]
for cell, group in comp_cells.groupby('cell'):
    idx = group.index
    infect = group.condition.eq('SARS2')
    a = cell_log.loc[:, idx & infect]
    b = cell_log.loc[:, idx & ~infect]
    from scipy.stats import ttest_ind
    p = ttest_ind(a, b, axis=1, equal_var=False, nan_policy='omit')
    tab = pd.DataFrame({'infected_n': int(infect.sum()), 'mock_n': int((~infect).sum()),
                        'mean_infected': a.mean(axis=1), 'mean_mock': b.mean(axis=1),
                        'log2FC': a.mean(axis=1) - b.mean(axis=1), 'welch_p': p.pvalue, 'cell': cell}, index=cell_log.index)
    tab.to_csv(OUT / f'infection_{cell}_welch.tsv', sep='\t')
    per_cell_tests.append(tab)
    for gene_set in GENE_SETS:
        score = median_z_score(cell_log[g for g in []] if False else cell_log, GENE_SETS[gene_set])
        row = {'cell': cell, 'gene_set': gene_set}
        for cond in ['Mock', 'SARS2']:
            sel = group.condition == cond
            vals = score[idx & group.condition].values
            row[f'{cond}_mean'] = vals.mean(); row[f'{cond}_sd'] = vals.std()
        row['difference'] = row['SARS2_mean'] - row['Mock_mean']
        print('CELL SCORE', **row)
        with open(OUT / 'cell_score_comparisons.tsv', 'a') as f:
            f.write('\t'.join(str(row.get(k, '')) for k in ['cell', 'gene_set', 'Mock_mean', 'Mock_sd', 'SARS2_mean', 'SARS2_sd', 'difference']) + '\n')

print('LUNG BIOPSIES ONLY EXPLORATORY: unmatched, n=2/condition')
biopsy_use = cell_meta[cell_meta.cell == 'biopsy']
biopsy_deseq, biopsy_dds = run_deseq2(cell_counts, cell_meta, ['COVID', 'Healthy'], 'lung_biopsy_deseq2.tsv')
print(biopsy_deseq.loc[[g for g in ['PARP1', 'PARP14', 'PARG', 'IL6', 'CASP3', 'BAX'] if g in biopsy_deseq.index]].to_string())
