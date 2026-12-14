#!/usr/bin/env python3
import itertools
import json
import math
import re
import warnings
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as stats
import statsmodels.api as sm
from scipy.optimize import brentq
from scipy.special import digamma, polygamma
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings('ignore', category=RuntimeWarning)
RAW = Path('/app/analysis/raw')
OUT = Path('/app/analysis/results')
OUT.mkdir(parents=True, exist_ok=True)
GENES = ['TNIK','COL1A1','COL1A2','COL3A1','FN1','ACTA2','TGFB1','MMP7','POSTN','SFTPC','PECAM1','GAPDH','ACTB','PPIA','RPLP0','EPCAM']
FIBROSIS = ['COL1A1','COL1A2','COL3A1','FN1','ACTA2','POSTN','MMP7']
HOUSEKEEPING = ['GAPDH','ACTB','PPIA','RPLP0']


def read_sdrf(acc):
    return pd.read_csv(RAW / f'{acc}.sdrf.txt', sep='\t', dtype=str)


def factor(d, name):
    matches = [c for c in d.columns if c.startswith('FactorValue') and name.lower() in c.lower()]
    if not matches:
        matches = [c for c in d.columns if c.startswith('Characteristics') and name.lower() in c.lower()]
    if not matches:
        raise KeyError((name, d.columns.tolist()))
    return d[matches[0]].fillna('')


def load_matrix(acc):
    files = sorted((RAW / f'{acc}_processed').glob('*sample_table.txt'))
    if not files:
        raise FileNotFoundError(acc)
    series = []
    for path in files:
        d = pd.read_csv(path, sep='\t')
        value_col = 'VALUE' if 'VALUE' in d.columns else d.columns[1]
        s = pd.Series(pd.to_numeric(d[value_col], errors='coerce').values, index=d.iloc[:, 0].astype(str), name=path.name.split('_sample_table')[0])
        series.append(s)
    matrix = pd.concat(series, axis=1).T
    return matrix


def read_adf(path):
    lines = Path(path).read_text(errors='replace').splitlines()
    header_index = None
    for i, line in enumerate(lines):
        if line.startswith('Block Column\t') or line.startswith('Composite Element Name\t') or line.startswith('Reporter Name\t'):
            header_index = i
            break
    if header_index is None:
        raise ValueError(f'No ADF header in {path}')
    return pd.read_csv(path, sep='\t', skiprows=header_index, dtype=str, low_memory=False)


def annotation_tokens(gene):
    d = json.load(open(RAW / f'{gene}_ensembl.json'))
    tokens = {gene, d['id']}
    for transcript in d.get('Transcript', d.get('transcript', [])):
        tokens.add(transcript['id'])
        tokens.add(transcript['id'].split('.')[0])
    uniprot_path = RAW / f'{gene}_uniprot.tsv'
    if uniprot_path.exists():
        u = pd.read_csv(uniprot_path, sep='\t', dtype=str)
        for _, row in u.iterrows():
            for column in ['Entry', 'RefSeq', 'Ensembl', 'EMBL']:
                if column not in u.columns or pd.isna(row[column]):
                    continue
                for token in re.split(r'[; ]+', str(row[column])):
                    token = token.strip()
                    if token and not token.isdigit():
                        tokens.add(token)
                        tokens.add(token.split('.')[0])
    return {t for t in tokens if t}


@lru_cache(maxsize=None)
def map_affy():
    d = read_adf(RAW / 'A-AFFY-44.adf.txt')
    result = {}
    for gene in GENES:
        tokens = annotation_tokens(gene)
        mask = pd.Series(False, index=d.index)
        for col in d.columns:
            if any(key in col.lower() for key in ['ensembl', 'swall', 'locus', 'refseq']):
                values = d[col].fillna('')
                pattern = r'(?<![A-Za-z0-9_])(?:' + '|'.join(re.escape(t) for t in sorted(tokens, key=len, reverse=True)) + r')(?![A-Za-z0-9_])'
                mask |= values.str.contains(pattern, regex=True)
        result[gene] = d.loc[mask, 'Composite Element Name'].dropna().astype(str).tolist()
    return result


@lru_cache(maxsize=None)
def map_agilent():
    d = read_adf(RAW / 'A-AGIL-28.adf.txt')
    result = {}
    for gene in GENES:
        tokens = annotation_tokens(gene)
        mask = pd.Series(False, index=d.index)
        for col in d.columns:
            if any(key in col.lower() for key in ['locus', 'ensembl', 'refseq']):
                values = d[col].fillna('')
                pattern = r'(?<![A-Za-z0-9_])(?:' + '|'.join(re.escape(t) for t in sorted(tokens, key=len, reverse=True)) + r')(?![A-Za-z0-9_])'
                mask |= values.str.contains(pattern, regex=True)
        result[gene] = d.loc[mask, 'Reporter Name'].dropna().astype(str).tolist()
    return result


@lru_cache(maxsize=None)
def map_illumina():
    d = read_adf(RAW / 'A-GEOD-10558.adf.txt')
    result = {}
    for gene in GENES:
        mask = pd.Series(False, index=d.index)
        for col in ['Comment[Symbol]', 'Comment[ILMN_Gene]']:
            if col in d.columns:
                mask |= d[col].fillna('').str.upper().eq(gene.upper())
        result[gene] = d.loc[mask, 'Reporter Name'].dropna().astype(str).tolist()
    return result


def gene_summary(matrix, probe_map):
    result = pd.DataFrame(index=matrix.index)
    audit = {}
    for gene in GENES:
        probes = [p for p in probe_map.get(gene, []) if p in matrix.columns]
        audit[gene] = {'annotated_probes': probe_map.get(gene, []), 'present_probes': probes}
        if probes:
            result[gene] = matrix[probes].median(axis=1, skipna=True)
    return result, audit


def design_frame(meta, terms):
    columns = {'Intercept': np.ones(len(meta), dtype=float)}
    for term in terms:
        if isinstance(term, tuple):
            name, spec = term
        else:
            name, spec = term, term
        values = spec(meta) if callable(spec) else meta[spec]
        if isinstance(values, pd.Series) and (values.dtype == object or str(values.dtype).startswith('category')):
            for level in sorted(values.unique())[1:]:
                columns[f'{name}={level}'] = (values == level).astype(float).values
        else:
            columns[name] = np.asarray(values, dtype=float)
    return pd.DataFrame(columns, index=meta.index)


def fit_moderated(X, Y, term_names, prior=None):
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    if Y.ndim == 1:
        Y = Y[:, None]
    keep = np.isfinite(Y).all(axis=0)
    Y = Y[:, keep]
    xtx_inv = np.linalg.pinv(X.T @ X)
    beta = xtx_inv @ X.T @ Y
    residual = Y - X @ beta
    rank = np.linalg.matrix_rank(X)
    df = X.shape[0] - rank
    s2 = np.sum(residual ** 2, axis=0) / df
    if prior is None:
        positive = s2[np.isfinite(s2) & (s2 > 0)]
        z = np.log(positive)
        e = z - digamma(df / 2) + math.log(df / 2)
        target_var = np.var(e, ddof=1) - polygamma(1, df / 2)
        if target_var <= 0:
            df0 = 1e6
        else:
            def objective(log_df0):
                return polygamma(1, np.exp(log_df0) / 2) - target_var
            lo, hi = math.log(1e-3), math.log(1e8)
            df0 = float(np.exp(brentq(objective, lo, hi)))
        s2_prior = float(np.exp(np.mean(e) + digamma(df0 / 2) - math.log(df0 / 2)))
    else:
        df0, s2_prior = prior
    s2_mod = (df * s2 + df0 * s2_prior) / (df + df0)
    results = []
    for term in term_names:
        j = list(X.shape[1] and term_names).index(term) if False else None
    return beta, s2, s2_mod, df, df0, s2_prior, xtx_inv, keep


def moderated_terms(X, Y, term_names, prior=None, full_names=None):
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    if Y.ndim == 1:
        Y = Y[:, None]
    beta, s2, s2_mod, df, df0, s2_prior, xtx_inv, keep = fit_moderated(X, Y, term_names, prior)
    results = {}
    if full_names is None:
        full_names = term_names
    for term in term_names:
        j = full_names.index(term)
        se = np.sqrt(s2_mod * xtx_inv[j, j])
        tval = beta[j] / se
        pval = 2 * stats.t.sf(np.abs(tval), df + df0)
        results[term] = {'beta': beta[j], 'se': se, 't': tval, 'p': pval, 'df_total': df + df0, 'df_prior': df0, 's2_prior': s2_prior}
    return results, (df0, s2_prior), keep


def moderated_gene_table(matrix, probe_map, meta, terms, target_terms, label):
    Xdf = design_frame(meta, terms)
    X = Xdf.values
    Y = matrix.values
    results, prior, keep = moderated_terms(X, Y, target_terms, full_names=list(Xdf.columns))
    probe_ids = np.array(matrix.columns)[keep]
    selected_probes = {p for probes in probe_map.values() for p in probes}
    rows = []
    for term in target_terms:
        p = results[term]['p']
        fdr = multipletests(p, method='fdr_bh')[1]
        for i, probe in enumerate(probe_ids):
            if probe not in selected_probes:
                continue
            rows.append({'dataset': label, 'level': 'probe', 'term': term, 'gene': next((g for g, ps in probe_map.items() if probe in ps), ''), 'probe': probe, 'beta': results[term]['beta'][i], 'se': results[term]['se'][i], 't': results[term]['t'][i], 'p': results[term]['p'][i], 'fdr_all_measured_probes': fdr[i]})
    summary, audit = gene_summary(matrix, probe_map)
    if len(summary.columns):
        gene_results, _, gene_keep = moderated_terms(X, summary.values, target_terms, prior=prior, full_names=list(Xdf.columns))
        genes = np.array(summary.columns)[gene_keep]
        for term in target_terms:
            p = gene_results[term]['p']
            fdr = multipletests(p, method='fdr_bh')[1]
            for i, gene in enumerate(genes):
                if gene not in GENES:
                    continue
                rows.append({'dataset': label, 'level': 'gene_median', 'term': term, 'gene': gene, 'probe': ';'.join(audit[gene]['present_probes']), 'beta': gene_results[term]['beta'][i], 'se': gene_results[term]['se'][i], 't': gene_results[term]['t'][i], 'p': gene_results[term]['p'][i], 'fdr_across_measured_genes': fdr[i]})
    return pd.DataFrame(rows), summary, audit, Xdf


def donor_effects(summary, meta, subtype):
    rows = []
    sub = meta[meta['molecule_subtype'] == subtype]
    for gene in summary.columns:
        long = pd.DataFrame({'donor': sub['donor'], 'cell': sub['cell_type'], 'ecm': sub['ecm_type'], 'value': summary.loc[sub.index, gene]})
        cell_means = long.groupby(['donor', 'cell'])['value'].mean().unstack('cell')
        ecm_effects = long.pivot(index='donor', columns='ecm', values='value')
        ecm_effects = ecm_effects['IPF'] - ecm_effects['control']
        donor_cell = long.groupby('donor')['cell'].first()
        ipf_cell_values = cell_means.loc[donor_cell == 'IPF', 'IPF'].values
        control_cell_values = cell_means.loc[donor_cell == 'control', 'control'].values
        effects = [
            ('IPF_cell_main', ipf_cell_values, control_cell_values, 'welch'),
            ('IPF_ECM_main_within_donor', ecm_effects.values, None, 'one_sample'),
            ('ECM_effect_IPF_minus_control_donors', ecm_effects.loc[donor_cell == 'IPF'].values, ecm_effects.loc[donor_cell == 'control'].values, 'welch'),
        ]
        for effect_name, first, second, test_kind in effects:
            if test_kind == 'welch':
                test = stats.ttest_ind(first, second, equal_var=False)
                difference = np.mean(first) - np.mean(second)
                se = np.sqrt(np.var(first, ddof=1)/len(first) + np.var(second, ddof=1)/len(second))
                df = se**4 / ((np.var(first, ddof=1)/len(first))**2/(len(first)-1) + (np.var(second, ddof=1)/len(second))**2/(len(second)-1))
                ci = stats.t.interval(0.95, df, loc=difference, scale=se)
                n = f'{len(first)} vs {len(second)}'
            else:
                test = stats.ttest_1samp(first, 0)
                difference = np.mean(first)
                ci = stats.t.interval(0.95, len(first)-1, loc=difference, scale=stats.sem(first))
                n = len(first)
            rows.append({'dataset': 'E-GEOD-45686', 'subtype': subtype, 'gene': gene, 'effect': effect_name, 'n': n, 'mean_difference': difference, 'ci95_low': ci[0], 'ci95_high': ci[1], 'p': test.pvalue})
    return pd.DataFrame(rows)


def fibrosis_score(summary, meta, mask, covariates=None):
    cols = [g for g in FIBROSIS if g in summary.columns]
    if not cols:
        return None
    z = summary.loc[mask, cols].apply(lambda x: (x - x.mean()) / x.std(ddof=1))
    return z.mean(axis=1)


def correlation_analysis(summary, meta, mask, label):
    if 'TNIK' not in summary:
        return []
    score = fibrosis_score(summary, meta, mask)
    rows = []
    if score is None:
        return rows
    x = summary.loc[mask, 'TNIK']
    rows.append({'dataset': label, 'analysis': 'TNIK_vs_fibrosis_score', 'n': int(mask.sum()), 'pearson_r': stats.pearsonr(x, score).statistic, 'pearson_p': stats.pearsonr(x, score).pvalue, 'spearman_rho': stats.spearmanr(x, score).statistic, 'spearman_p': stats.spearmanr(x, score).pvalue})
    return rows


def nb_gene(counts, meta, gene, size_factors):
    y = counts.loc[gene].astype(float).values
    Xdf = design_frame(meta, [('IPF', lambda d: (d['diagnosis'] == 'IPF').astype(float)), ('male', lambda d: (d['sex'] == 'male').astype(float))])
    X = Xdf.values
    log_library = np.log(counts.sum(axis=0).astype(float).values)
    offset = np.log(size_factors)
    model = sm.NegativeBinomial(y, X, offset=offset, loglike_method='nb2')
    fit = model.fit(method='bfgs', maxiter=500, disp=0)
    beta = fit.params[1]
    se = fit.bse[1]
    p = fit.pvalues[1]
    logcpm = np.log2((y + 0.5) / counts.sum(axis=0).astype(float).values * 1e6)
    ipf = (meta['diagnosis'] == 'IPF').values
    observed = logcpm[ipf].mean() - logcpm[~ipf].mean()
    n_ipf = int(ipf.sum()); n_total = len(ipf)
    extremes = 0; total = 0
    for combo in itertools.combinations(range(n_total), n_ipf):
        perm = np.zeros(n_total, dtype=bool); perm[list(combo)] = True
        stat = logcpm[perm].mean() - logcpm[~perm].mean()
        extremes += abs(stat) >= abs(observed) - 1e-12
        total += 1
    return {'gene': gene, 'beta_log2': beta / math.log(2), 'se_log2': se / math.log(2), 'wald_p': p, 'alpha': fit.params[-1], 'mean_logCPM_IPF': logcpm[ipf].mean(), 'mean_logCPM_control': logcpm[~ipf].mean(), 'permutation_p': (extremes + 1) / (total + 1), 'permutations': total}


all_tables = []
audits = {}
correlations = []

# E-GEOD-53845: bulk lung, two-color log ratios.
acc = 'E-GEOD-53845'
meta = read_sdrf(acc)
meta = meta[factor(meta, 'diagnosis').isin(['IPF', 'control'])].copy()
meta['sample'] = meta['Source Name'].str.split().str[0]
meta = meta.set_index('sample')
meta['diagnosis'] = factor(meta, 'diagnosis')
meta['sex'] = factor(meta, 'sex')
meta['source'] = factor(meta, 'source')
matrix = load_matrix(acc).loc[meta.index]
probe_map = map_agilent()
meta['IPF_binary'] = (meta['diagnosis'] == 'IPF').astype(float)
meta['male'] = (meta['sex'] == 'male').astype(float)
table, summary, audit, Xdf = moderated_gene_table(matrix, probe_map, meta, ['IPF_binary', 'male'], ['IPF_binary'], acc)
all_tables.append(table)
audits[acc] = audit
correlations += correlation_analysis(summary, meta, meta['diagnosis'] == 'IPF', acc)
source_design = design_frame(meta, ['IPF_binary', 'male', 'source'])
rank_audit = [{'model': 'E-GEOD-53845 diagnosis + sex', 'columns': source_design.shape[1] - 2, 'rank': int(np.linalg.matrix_rank(design_frame(meta, ['IPF_binary', 'male']).values)), 'identifiable': True}, {'model': 'E-GEOD-53845 diagnosis + sex + source', 'columns': source_design.shape[1], 'rank': int(np.linalg.matrix_rank(source_design.values)), 'identifiable': bool(np.linalg.matrix_rank(source_design.values) == source_design.shape[1])}]
(OUT / 'E-GEOD-53845_gene_expression.tsv').write_text(summary.to_csv(sep='\t'))
(OUT / 'E-GEOD-53845_metadata.tsv').write_text(meta.to_csv(sep='\t'))

# E-GEOD-24206: donor-level early/advanced severity.
acc = 'E-GEOD-24206'
meta = read_sdrf(acc).copy()
meta['sample'] = meta['Source Name'].str.split().str[0]
meta = meta.set_index('sample')
meta['phenotype'] = factor(meta, 'phenotype')
meta['age'] = pd.to_numeric(factor(meta, 'age'), errors='coerce')
meta['gender'] = factor(meta, 'gender')
meta['source'] = factor(meta, 'lung source')
meta['tissue'] = factor(meta, 'tissue')
description = meta['Comment [Sample_description]']
meta['donor'] = description.str.replace(r'[LU]$', '', regex=True)
matrix = load_matrix(acc).loc[meta.index]
probe_map = map_affy()
summary_samples, audit = gene_summary(matrix, probe_map)
donor_matrix = matrix.groupby(meta['donor']).median()
donor_meta = meta.groupby('donor').first()
donor_meta['severity'] = donor_meta['phenotype'].map({'healthy': 0, 'early idiopathic pulmonary fibrosis (IPF)': 1, 'advanced idiopathic pulmonary fibrosis (IPF)': 2})
donor_meta['male'] = (donor_meta['gender'] == 'male').astype(float)
table, summary, audit, _ = moderated_gene_table(donor_matrix, probe_map, donor_meta, ['severity'], ['severity'], acc + '_donor_trend')
all_tables.append(table)
# Early vs advanced among IPF donors, with age and sex sensitivity.
ipf_donors = donor_meta[donor_meta['severity'] > 0].copy()
ipf_donors['advanced'] = (ipf_donors['severity'] == 2).astype(float)
ipf_donors['age'] = ipf_donors['age'].astype(float)
table_ea, _, _, _ = moderated_gene_table(donor_matrix.loc[ipf_donors.index], probe_map, ipf_donors, ['advanced'], ['advanced'], acc + '_advanced_vs_early')
all_tables.append(table_ea)
table_ea_adj, _, _, _ = moderated_gene_table(donor_matrix.loc[ipf_donors.index], probe_map, ipf_donors, ['advanced', 'age', 'male'], ['advanced'], acc + '_advanced_vs_early_age_sex')
all_tables.append(table_ea_adj)
correlations += correlation_analysis(summary, donor_meta, donor_meta['severity'] > 0, acc + '_IPF_donors')
audits[acc] = audit
(OUT / 'E-GEOD-24206_donor_expression.tsv').write_text(summary.to_csv(sep='\t'))
(OUT / 'E-GEOD-24206_donor_metadata.tsv').write_text(donor_meta.to_csv(sep='\t'))
confounding = pd.crosstab(donor_meta['severity'], donor_meta['source'])
confounding.to_csv(OUT / 'E-GEOD-24206_severity_source_confounding.tsv', sep='\t')
severity_source_design = design_frame(donor_meta, ['severity', 'source'])
rank_audit.append({'model': 'E-GEOD-24206 severity + source', 'columns': severity_source_design.shape[1], 'rank': int(np.linalg.matrix_rank(severity_source_design.values)), 'identifiable': bool(np.linalg.matrix_rank(severity_source_design.values) == severity_source_design.shape[1])})

# E-GEOD-44723: primary human fibroblasts.
acc = 'E-GEOD-44723'
meta = read_sdrf(acc).copy()
meta['sample'] = meta['Source Name'].str.split().str[0]
meta = meta.set_index('sample')
meta['status'] = factor(meta, 'status')
meta['age'] = pd.to_numeric(factor(meta, 'age'), errors='coerce')
meta['sex'] = factor(meta, 'sex')
meta['IPF_binary'] = (meta['status'] != 'normal').astype(float)
meta['male'] = (meta['sex'] == 'male').astype(float)
matrix = load_matrix(acc).loc[meta.index]
probe_map = map_affy()
table, summary, audit, _ = moderated_gene_table(matrix, probe_map, meta, ['IPF_binary', 'age', 'male'], ['IPF_binary'], acc)
all_tables.append(table)
audits[acc] = audit
correlations += correlation_analysis(summary, meta, meta['IPF_binary'] == 1, acc + '_IPF_fibroblasts')
(OUT / 'E-GEOD-44723_gene_expression.tsv').write_text(summary.to_csv(sep='\t'))
(OUT / 'E-GEOD-44723_metadata.tsv').write_text(meta.to_csv(sep='\t'))

# E-GEOD-45686: paired donor x ECM x RNA-fraction experiment.
acc = 'E-GEOD-45686'
meta = read_sdrf(acc).copy()
meta['sample'] = meta['Source Name'].str.split().str[0]
meta = meta.set_index('sample')
meta['donor'] = factor(meta, 'cell line')
meta['cell_type'] = factor(meta, 'cell type').map({'IPF lung fibroblast': 'IPF', 'control lung fibroblast': 'control'})
meta['ecm_type'] = factor(meta, 'ecm type')
meta['molecule_subtype'] = factor(meta, 'molecule subtype')
meta['batch'] = factor(meta, 'batch')
meta['IPF_cell'] = (meta['cell_type'] == 'IPF').astype(float)
meta['IPF_ECM'] = (meta['ecm_type'] == 'IPF').astype(float)
meta['interaction'] = meta['IPF_cell'] * meta['IPF_ECM']
matrix = load_matrix(acc).loc[meta.index]
probe_map = map_illumina()
summary, audit = gene_summary(matrix, probe_map)
audits[acc] = audit
for subtype in sorted(meta['molecule_subtype'].unique()):
    submeta = meta[meta['molecule_subtype'] == subtype].copy()
    submatrix = matrix.loc[submeta.index]
    donor_terms = [(f'donor={donor}', lambda d, donor=donor: (d['donor'] == donor).astype(float)) for donor in sorted(submeta['donor'].unique())[1:]]
    donor_names = [f'donor={donor}' for donor in sorted(submeta['donor'].unique())[1:]]
    terms = donor_terms + [('IPF_ECM', lambda d: d['IPF_ECM']), ('interaction', lambda d: d['interaction'])]
    term_names = ['Intercept'] + donor_names + ['IPF_ECM', 'interaction']
    Xdf = design_frame(submeta, terms)
    Xdf.columns = term_names
    full_design = design_frame(submeta, [(f'donor={donor}', lambda d, donor=donor: (d['donor'] == donor).astype(float)) for donor in sorted(submeta['donor'].unique())[1:]] + [('IPF_cell', lambda d: d['IPF_cell']), ('IPF_ECM', lambda d: d['IPF_ECM']), ('interaction', lambda d: d['interaction'])])
    rank_audit.append({'model': f'E-GEOD-45686 {subtype} donor + cell + ECM + interaction', 'columns': full_design.shape[1], 'rank': int(np.linalg.matrix_rank(full_design.values)), 'identifiable': bool(np.linalg.matrix_rank(full_design.values) == full_design.shape[1])})
    table, _, _, _ = moderated_gene_table(submatrix, probe_map, submeta, terms, term_names, acc + '_' + subtype)
    all_tables.append(table)
    all_tables.append(donor_effects(summary, meta, subtype))
(OUT / 'E-GEOD-45686_gene_expression.tsv').write_text(summary.to_csv(sep='\t'))
(OUT / 'E-GEOD-45686_metadata.tsv').write_text(meta.to_csv(sep='\t'))

# E-GEOD-52463: independent bulk RNA-seq counts.
acc = 'E-GEOD-52463'
meta = read_sdrf(acc)
meta = meta[meta['Derived Array Data File'].fillna('').str.endswith('.genes.txt')].drop_duplicates('Source Name').copy()
meta['sample'] = meta['Source Name'].str.split().str[0]
meta = meta.set_index('sample')
meta['diagnosis'] = factor(meta, 'disease').map({'idiopathic pulmonary fibrosis': 'IPF', 'normal': 'control'})
meta['sex'] = factor(meta, 'sex')
counts = pd.DataFrame(index=pd.Index([], name='gene'), columns=meta.index, dtype=float)
for sample, row in meta.iterrows():
    filename = row['Derived Array Data File']
    d = pd.read_csv(RAW / f'{acc}_processed' / filename, sep='\t', header=None, names=['gene', 'count'])
    counts[sample] = d.set_index('gene')['count']
counts = counts.astype(float)
positive_genes = (counts > 0).all(axis=1)
log_counts = np.log(counts.loc[positive_genes].values)
log_geometric_mean = log_counts.mean(axis=1, keepdims=True)
size_factors = np.exp(np.median(log_counts - log_geometric_mean, axis=0))
size_factors = size_factors / np.exp(np.mean(np.log(size_factors)))
annotation = json.load(open(RAW / 'gene_annotation_summary.json'))
gene_ids = {gene: annotation[gene]['id'] for gene in GENES}
rows = []
for gene, ensembl_id in gene_ids.items():
    if ensembl_id in counts.index:
        rows.append(nb_gene(counts, meta, ensembl_id, size_factors))
rna_table = pd.DataFrame(rows)
if len(rna_table):
    rna_table['fdr_across_tested_genes'] = multipletests(rna_table['wald_p'], method='fdr_bh')[1]
all_tables.append(rna_table)
counts.loc[[gene_id for gene_id in gene_ids.values() if gene_id in counts.index]].to_csv(OUT / 'E-GEOD-52463_selected_gene_counts.tsv', sep='\t')
(OUT / 'E-GEOD-52463_metadata.tsv').write_text(meta.to_csv(sep='\t'))

combined = pd.concat([t for t in all_tables if len(t)], ignore_index=True, sort=False)
combined.to_csv(OUT / 'expression_effects_all.tsv', sep='\t', index=False)
pd.DataFrame(correlations).to_csv(OUT / 'fibrosis_score_correlations.tsv', sep='\t', index=False)
(OUT / 'probe_annotation_audit.json').write_text(json.dumps(audits, indent=2))
pd.DataFrame(rank_audit).to_csv(OUT / 'model_rank_audit.tsv', sep='\t', index=False)

print('Probe annotation audit:')
for acc, audit in audits.items():
    print(acc, {g: len(v['present_probes']) for g, v in audit.items()})
print('\nTNIK probe-level results:')
print(combined[(combined['gene'] == 'TNIK') & (combined['level'] == 'probe')][['dataset','term','probe','beta','p','fdr_all_measured_probes']].to_string(index=False))
print('\nTNIK gene-level results:')
print(combined[(combined['gene'] == 'TNIK') & (combined['level'] == 'gene_median')][['dataset','term','probe','beta','p','fdr_across_measured_genes']].to_string(index=False))
print('\nControl gene-level results:')
print(combined[(combined['gene'] != 'TNIK') & (combined['level'] == 'gene_median')][['dataset','term','gene','beta','p','fdr_across_measured_genes']].to_string(index=False))
print('\nRNA-seq selected genes:')
print(rna_table.to_string(index=False))
print('\nFibrosis-score correlations:')
print(pd.DataFrame(correlations).to_string(index=False))
print('\nSeverity/source donor cross-tab:')
print(confounding.to_string())
