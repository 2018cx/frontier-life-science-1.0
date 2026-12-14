import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests
import subprocess
from scipy.stats import hypergeom, t as student_t
from scipy.special import digamma, polygamma
from scipy.optimize import brentq

BASE = Path('/app/data/arrayexpress')
OUT = Path('/app/analysis')


def bh(pvalues):
    p = np.asarray(pvalues, dtype=float)
    order = np.argsort(p)
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    result = np.empty_like(ranked)
    result[order] = np.minimum(ranked, 1.0)
    return result


def quantile_normalize(frame):
    values = frame.to_numpy(dtype=float)
    ranks = np.argsort(np.argsort(values, axis=0), axis=0)
    sorted_means = np.sort(values, axis=0).mean(axis=1)
    normalized = np.empty_like(values)
    for column in range(values.shape[1]):
        normalized[ranks[:, column], column] = sorted_means
    return pd.DataFrame(normalized, index=frame.index, columns=frame.columns)


def load_expression(accession):
    directory = BASE / accession
    files = sorted(directory.glob('*_sample_table.txt'))
    frames = []
    for path in files:
        sample = path.name.split('_sample_table')[0]
        frame = pd.read_csv(path, sep='\t').set_index('ID_REF')['VALUE'].rename(sample)
        frames.append(frame)
    expression = pd.concat(frames, axis=1)
    sdrf = pd.read_csv(BASE / f'{accession}.sdrf.txt', sep='\t')
    sdrf['sample'] = sdrf['Source Name'].str.split().str[0]
    sdrf = sdrf.set_index('sample').loc[expression.columns]
    if accession == 'E-GEOD-18010':
        if expression.max().max() > 100:
            expression = np.log2(expression.clip(lower=1))
        expression = quantile_normalize(expression)
    else:
        expression = quantile_normalize(expression)
    keep = ~expression.index.str.startswith('AFFX-')
    keep &= (expression > 5).sum(axis=1) >= max(2, int(np.ceil(expression.shape[1] / 4)))
    expression = expression.loc[keep]
    return expression, sdrf


def linear_contrasts(expression, design, contrast_names):
    y = expression.to_numpy(dtype=float).T
    x = np.asarray(design, dtype=float)
    df_resid = x.shape[0] - np.linalg.matrix_rank(x)
    pinv = np.linalg.pinv(x)
    beta = pinv @ y
    residuals = y - x @ beta
    sigma2 = np.sum(residuals ** 2, axis=0) / df_resid
    covariance = pinv @ pinv.T
    log_variance = np.log(np.maximum(sigma2, 1e-12))
    excess_variance = max(0.0, float(np.var(log_variance, ddof=1) - polygamma(1, df_resid / 2)))
    if excess_variance > 0:
        df_prior = float(2 * brentq(lambda value: polygamma(1, value / 2) - excess_variance, 0.01, 1e6))
    else:
        df_prior = 1e6
    mean_adjustment = float(np.mean(log_variance) - digamma(df_resid / 2) + np.log(df_resid / 2))
    prior_variance = float(np.exp(mean_adjustment + digamma(df_prior / 2) - np.log(df_prior / 2)))
    posterior_variance = (df_prior * prior_variance + df_resid * sigma2) / (df_prior + df_resid)
    output = {}
    for name, contrast in contrast_names.items():
        contrast = np.asarray(contrast, dtype=float)
        estimate = contrast @ beta
        variance = sigma2 * (contrast @ covariance @ contrast)
        tstat = estimate / np.sqrt(np.maximum(variance, 1e-12))
        pvalue = 2 * student_t.sf(np.abs(tstat), df_resid)
        qvalue = bh(pvalue)
        moderated_t = estimate / np.sqrt(np.maximum(posterior_variance * (contrast @ covariance @ contrast), 1e-12))
        moderated_p = 2 * student_t.sf(np.abs(moderated_t), df_resid + df_prior)
        moderated_q = bh(moderated_p)
        output[name] = pd.DataFrame({
            'probe_id': expression.index,
            'log2FC': estimate,
            't_statistic': tstat,
            'p_value': pvalue,
            'q_value': qvalue,
            'moderated_t': moderated_t,
            'moderated_p_value': moderated_p,
            'moderated_q_value': moderated_q,
            'mean_expression': y.mean(axis=0),
        }).set_index('probe_id')
        output[name].attrs['empirical_bayes_prior_df'] = df_prior
        output[name].attrs['empirical_bayes_prior_variance'] = prior_variance
    return output, df_resid


def load_go_terms():
    terms = {}
    current = None
    with open('/app/data/go-basic.obo') as handle:
        for line in handle:
            if line.strip() == '[Term]':
                current = {}
            elif line.startswith('id: ') and current is not None:
                current['id'] = line.strip()[4:]
            elif line.startswith('name: ') and current is not None:
                current['name'] = line.strip()[6:]
            elif line.strip() == '' and current is not None:
                if current.get('id') and not current.get('obsolete'):
                    terms[current['id']] = current['name']
                current = None
    return terms


def go_enrichment(results, annotation, label, min_probes=5):
    go_terms = load_go_terms()
    probe_go = {}
    for probe, value in annotation['Composite Element Database Entry[go]'].items():
        if pd.isna(value):
            continue
        ids = sorted(set(re.findall(r'GO:\d+', str(value))))
        if ids:
            probe_go[probe] = ids
    background = set(probe_go)
    for threshold in [0.05, 0.01]:
        hits = set(results.index[(results['moderated_q_value'] < threshold)])
        annotated_hits = hits & background
        rows = []
        term_probes = {}
        for probe, ids in probe_go.items():
            for term in ids:
                term_probes.setdefault(term, set()).add(probe)
        for term, probes in term_probes.items():
            if len(probes) < min_probes:
                continue
            overlap = len(probes & annotated_hits)
            if overlap == 0:
                continue
            pvalue = hypergeom.sf(overlap - 1, len(background), len(probes), len(annotated_hits))
            rows.append({
                'GO_term': term,
                'GO_name': go_terms.get(term, ''),
                'n_background_probes': len(probes),
                'n_DE_probes_in_term': overlap,
                'n_DE_annotated_probes': len(annotated_hits),
                'p_value': pvalue,
            })
        if not rows:
            continue
        enrichment = pd.DataFrame(rows).sort_values('p_value')
        enrichment['q_value'] = bh(enrichment['p_value'])
        enrichment['fdr_threshold'] = threshold
        enrichment['contrast'] = label
        enrichment.to_csv(OUT / f'go_enrichment_18010_{label}_fdr{threshold}.tsv', sep='\t', index=False)
        if threshold == 0.05:
            print('\nGO enrichment', label, 'DE probes', len(hits), 'annotated', len(annotated_hits))
            print(enrichment.head(15).to_string(index=False))


def candidate_gene_probes(annotation):
    symbols = ['Il4ra', 'Il4', 'Il13', 'Il13ra1', 'Stat6', 'Ccl11', 'Ccl24', 'Ccl26',
               'Muc5ac', 'Clca1', 'Arg1', 'Chia', 'Il5', 'Il33', 'Tslp', 'Il1rl1',
               'Ccl2', 'Ccl5', 'Cxcl10', 'Ifng', 'Il17a', 'Nos2', 'Acta2', 'Myl9',
               'Cnn1', 'Tagln', 'Gata3', 'Il4ra', 'Socs1', 'Cish']
    cache_path = OUT / 'mygene_mouse_candidates.json'
    if cache_path.exists():
        cache = json.load(open(cache_path))
    else:
        cache = {}
    for symbol in symbols:
        if symbol in cache:
            continue
        url = ('https://mygene.info/v3/query?q=' + symbol +
               '&species=mouse&fields=symbol%2Centrezgene%2Crefseq')
        response = subprocess.run(['curl', '--http1.1', '--retry', '10', '--retry-all-errors',
                                   '--connect-timeout', '20', '-fsSL', url],
                                  stdout=subprocess.PIPE, check=True)
        cache[symbol] = json.loads(response.stdout)
        json.dump(cache, open(cache_path, 'w'), indent=2)
    mapping = {}
    for symbol, payload in cache.items():
        hits = payload.get('hits', [])
        hit = next((h for h in hits if h.get('symbol', '').lower() == symbol.lower()), None)
        if hit is None:
            continue
        refseq = hit.get('refseq', {}).get('rna', [])
        if isinstance(refseq, str):
            refseq = [refseq]
        for accession in refseq:
            versionless = re.sub(r'\.\d+$', '', accession)
            matches = annotation.index[annotation['Composite Element Database Entry[refseq]'].fillna('').str.contains(versionless, regex=False)]
            for probe in matches:
                mapping.setdefault(probe, set()).add(symbol)
    return {probe: sorted(values) for probe, values in mapping.items()}


def main():
    annotation = pd.read_csv(BASE / 'A-AFFY-45.adf.txt', sep='\t', skiprows=14, low_memory=False)
    annotation = annotation.set_index('Composite Element Name')
    annotation.index = annotation.index.astype(str)

    expression18010, sdrf18010 = load_expression('E-GEOD-18010')
    groups = sdrf18010['FactorValue [STRAIN OR LINE]']
    allele = groups.str.contains('R576').astype(float).to_numpy()
    tg = groups.str.contains('IL-13tg').astype(float).to_numpy()
    design = np.column_stack([np.ones(len(groups)), allele, tg, allele * tg])
    contrasts = {
        'allele_R_vs_Q_without_IL13tg': [0, 1, 0, 0],
        'allele_R_vs_Q_with_IL13tg': [0, 1, 0, 1],
        'IL13tg_vs_without_in_Q': [0, 0, 1, 0],
        'IL13tg_vs_without_in_R': [0, 0, 1, 1],
        'allele_by_IL13tg_interaction': [0, 0, 0, 1],
    }
    results18010, df18010 = linear_contrasts(expression18010, design, contrasts)
    all_results = []
    for contrast, result in results18010.items():
        result = result.copy()
        result['contrast'] = contrast
        all_results.append(result.reset_index())
        result.reset_index().to_csv(OUT / f'expression_18010_{contrast}.tsv', sep='\t', index=False)
        print('\n18010', contrast, 'FDR<0.05', int((result.moderated_q_value < 0.05).sum()),
              'FDR<0.01', int((result.moderated_q_value < 0.01).sum()))
    pd.concat(all_results).to_csv(OUT / 'expression_18010_all_contrasts.tsv', sep='\t', index=False)
    go_enrichment(results18010['allele_R_vs_Q_with_IL13tg'], annotation, 'allele_R_vs_Q_with_IL13tg')
    go_enrichment(results18010['allele_by_IL13tg_interaction'], annotation, 'allele_by_IL13tg_interaction')

    expression26476, sdrf26476 = load_expression('E-GEOD-26476')
    transgene = (sdrf26476['FactorValue [SMP8-IL4R TRANSGENE]'] == '+/-').astype(float).to_numpy()
    global_ko = (sdrf26476['FactorValue [IL4R GENOTYPE]'] == '-/-').astype(float).to_numpy()
    design2 = np.column_stack([np.ones(len(sdrf26476)), transgene, global_ko])
    contrasts2 = {
        'smooth_muscle_IL4R_rescue_vs_global_KO': [0, 1, 0],
        'global_WT_vs_global_KO': [0, 0, -1],
        'smooth_muscle_rescue_vs_WT': [0, 1, -1],
    }
    results26476, df26476 = linear_contrasts(expression26476, design2, contrasts2)
    all_results2 = []
    for contrast, result in results26476.items():
        result = result.copy()
        result['contrast'] = contrast
        all_results2.append(result.reset_index())
        result.reset_index().to_csv(OUT / f'expression_26476_{contrast}.tsv', sep='\t', index=False)
        print('\n26476', contrast, 'FDR<0.05', int((result.moderated_q_value < 0.05).sum()),
              'nominal_p<0.05', int((result.p_value < 0.05).sum()))
    pd.concat(all_results2).to_csv(OUT / 'expression_26476_all_contrasts.tsv', sep='\t', index=False)

    mapping = candidate_gene_probes(annotation)
    candidate_rows = []
    for contrast, result in results18010.items():
        for probe, symbols in mapping.items():
            if probe not in result.index:
                continue
            for symbol in symbols:
                row = result.loc[probe].to_dict()
                row.update({'probe_id': probe, 'gene_symbol': symbol, 'contrast': contrast, 'study': 'E-GEOD-18010'})
                candidate_rows.append(row)
    for contrast, result in results26476.items():
        for probe, symbols in mapping.items():
            if probe not in result.index:
                continue
            for symbol in symbols:
                row = result.loc[probe].to_dict()
                row.update({'probe_id': probe, 'gene_symbol': symbol, 'contrast': contrast, 'study': 'E-GEOD-26476'})
                candidate_rows.append(row)
    candidates = pd.DataFrame(candidate_rows)
    candidates.to_csv(OUT / 'candidate_gene_expression.tsv', sep='\t', index=False)
    if not candidates.empty:
        print('\nCandidate genes, IL4R-relevant contrasts:')
        selected = candidates[((candidates.study == 'E-GEOD-18010') &
                               (candidates.contrast.isin(['allele_R_vs_Q_with_IL13tg', 'allele_by_IL13tg_interaction']))) |
                              ((candidates.study == 'E-GEOD-26476') &
                               (candidates.contrast.isin(['smooth_muscle_IL4R_rescue_vs_global_KO', 'global_WT_vs_global_KO'])))]
        print(selected[['study', 'gene_symbol', 'probe_id', 'contrast', 'log2FC', 'p_value', 'q_value']].to_string(index=False))

    summary = {
        'E-GEOD-18010': {
            'n_samples': expression18010.shape[1],
            'n_probes_tested': expression18010.shape[0],
            'design': 'log2 expression ~ R576_allele + IL13_transgene + interaction',
            'residual_df': df18010,
            'empirical_bayes_prior_df': results18010['allele_by_IL13tg_interaction'].attrs['empirical_bayes_prior_df'],
            'group_n': groups.value_counts().to_dict(),
            'moderated_FDR_0.05_counts': {name: int((result.moderated_q_value < 0.05).sum()) for name, result in results18010.items()},
            'moderated_FDR_0.01_counts': {name: int((result.moderated_q_value < 0.01).sum()) for name, result in results18010.items()},
        },
        'E-GEOD-26476': {
            'n_samples': expression26476.shape[1],
            'n_probes_tested': expression26476.shape[0],
            'design': 'log2 expression ~ smooth_muscle_IL4R_transgene + global_IL4R_KO',
            'residual_df': df26476,
            'empirical_bayes_prior_df': results26476['smooth_muscle_IL4R_rescue_vs_global_KO'].attrs['empirical_bayes_prior_df'],
            'group_n': sdrf26476['Comment [Sample_description]'].value_counts().to_dict(),
            'moderated_FDR_0.05_counts': {name: int((result.moderated_q_value < 0.05).sum()) for name, result in results26476.items()},
            'nominal_p_0.05_counts': {name: int((result.p_value < 0.05).sum()) for name, result in results26476.items()},
        },
    }
    json.dump(summary, open(OUT / 'expression_summary.json', 'w'), indent=2, default=lambda value: value.item() if hasattr(value, 'item') else str(value))
    print('\nSUMMARY')
    print(json.dumps(summary, indent=2,
                     default=lambda value: value.item() if hasattr(value, 'item') else str(value)))


if __name__ == '__main__':
    main()
