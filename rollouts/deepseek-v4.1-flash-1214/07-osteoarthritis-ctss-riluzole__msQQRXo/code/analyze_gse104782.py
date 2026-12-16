import gzip
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf


BASE = Path('/app/data/raw')
OUT = Path('/app/analysis/out')

GENES = sorted(set('''
CTSS CTSB CTSD CTSK CTSL CTSG CTSA CTSC CTSE CTSF CTSH CTSO
MMP1 MMP2 MMP3 MMP9 MMP13 ADAMTS1 ADAMTS4 ADAMTS5 ADAMTS7 ADAMTS9
PLAT PLAU PLAUR TIMP1 TIMP2 TIMP3 TIMP4
IL1A IL1B IL6 CXCL1 CXCL2 CXCL8 CCL2 TNF NFKB1 RELA NFKBIA CHI3L1 SPP1
COL1A1 COL1A2 COL2A1 COL3A1 COL9A1 COL9A2 COL9A3 COL10A1 COL11A1 COL11A2
ACAN VCAN PRG4 COMP SOX9 RUNX2 IHH ALPL SP7
MKI67 TOP2A PCNA STMN1 CENPF TUBB
CD68 PTPRC LYZ CCL3 CCL4 CSF1R TYROBP CD14 ITGAM
'''.split()))


def main():
    with gzip.open(BASE / 'GSE104782_allcells_UMI_count.txt.gz', 'rt') as f:
        cells = f.readline().rstrip('\n').split('\t')[1:]
        n_cells = len(cells)
        library = np.zeros(n_cells, dtype=np.int64)
        selected = {}
        gene_count = 0
        duplicate_genes = []
        seen = set()
        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) != n_cells + 1:
                raise RuntimeError(f'row width {len(parts)} for {parts[0]}')
            gene = parts[0]
            x = np.fromiter(map(int, parts[1:]), dtype=np.int64, count=n_cells)
            library += x
            gene_count += 1
            if gene in seen:
                duplicate_genes.append(gene)
            seen.add(gene)
            if gene in GENES:
                selected[gene] = x

    genes_missing = sorted(set(GENES) - set(selected))
    labels = pd.read_excel(
        BASE / 'GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx'
    )
    barcode_map = pd.read_csv(BASE / 'GSE104782_all_processed_data_barcode.txt.gz', sep='\t')
    meta = pd.DataFrame({'cell': cells, 'library': library})
    meta = meta.merge(labels[['Cell', 'Cluster', 'Raw reads', 'Clean reads', 'Aligned reads', 'Gene number']],
                      left_on='cell', right_on='Cell', how='left')
    meta = meta.merge(barcode_map[['cell', 'processed_file']], on='cell', how='left')
    meta['patient'] = meta['cell'].str.extract(r'^(OA\d+)')
    meta['region'] = meta['cell'].str.extract(r'^(OA\d+_S\d+)')
    meta['clustered'] = meta['Cluster'].notna()

    expr = {}
    for gene, x in selected.items():
        expr[gene] = np.log1p(x / library * 10000.0)
    expr = pd.DataFrame(expr, index=cells)
    meta = meta.set_index('cell').join(expr)
    meta['CTSS_pos'] = (selected['CTSS'] > 0).astype(int)
    meta['log_library'] = np.log1p(meta['library'])

    degrade_genes_a = ['MMP1', 'MMP3', 'MMP9', 'MMP13', 'ADAMTS4', 'ADAMTS5',
                       'CTSK', 'CTSB', 'CTSL', 'PLAU', 'PLAUR']
    degrade_genes_small = ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5', 'CTSK', 'PLAU']
    inflammatory_genes = ['IL1B', 'IL6', 'CXCL1', 'CXCL2', 'CXCL8', 'CCL2', 'TNF',
                          'NFKB1', 'RELA', 'NFKBIA', 'CHI3L1', 'SPP1']
    matrix_genes = ['COL2A1', 'COL9A1', 'COL9A2', 'COL9A3', 'ACAN', 'COMP', 'PRG4', 'SOX9']
    fibrosis_genes = ['COL1A1', 'COL1A2', 'COL3A1', 'FN1' if 'FN1' in expr.columns else 'COL1A1']
    hypertrophy_genes = ['COL10A1', 'MMP13', 'RUNX2', 'IHH', 'ALPL', 'SP7']
    prolif_genes = ['MKI67', 'TOP2A', 'PCNA', 'STMN1', 'CENPF', 'TUBB']

    # FN1 was not included in GENES above; remove it on the named panel.
    fibrosis_genes = ['COL1A1', 'COL1A2', 'COL3A1']
    panels = {
        'ecm_degradation_broad': degrade_genes_a,
        'ecm_degradation_small': degrade_genes_small,
        'inflammatory_stress': inflammatory_genes,
        'cartilage_matrix': matrix_genes,
        'fibrosis': fibrosis_genes,
        'hypertrophy': hypertrophy_genes,
        'proliferation': prolif_genes,
    }
    for name, gl in panels.items():
        available = [g for g in gl if g in expr.columns]
        z = (expr[available] - expr[available].mean()) / expr[available].std(ddof=0)
        meta[name] = z.mean(axis=1)
        panels[name] = available

    lab = meta[meta['clustered']].copy()
    cluster_order = ['HomC', 'RegC', 'ProC', 'preHTC', 'HTC', 'FC', 'EC']
    cluster_order = [x for x in cluster_order if x in set(lab['Cluster'])]
    lab['Cluster'] = pd.Categorical(lab['Cluster'], categories=cluster_order, ordered=True)

    rows = []
    for cluster in cluster_order:
        q = lab[lab['Cluster'] == cluster]
        rows.append({
            'cluster': cluster,
            'cells': len(q),
            'patients': q['patient'].nunique(),
            'CTSS_pos_n': int(q['CTSS_pos'].sum()),
            'CTSS_pos_pct': 100 * q['CTSS_pos'].mean(),
            'CTSS_mean_logCP10K': q['CTSS'].mean(),
            'CTSS_median_logCP10K': q['CTSS'].median(),
            'CTSS_raw_UMI_per_cell': float(selected['CTSS'][meta.index.get_indexer(q.index)].mean()),
            'ecm_degradation_broad': q['ecm_degradation_broad'].mean(),
            'inflammatory_stress': q['inflammatory_stress'].mean(),
            'cartilage_matrix': q['cartilage_matrix'].mean(),
            'fibrosis': q['fibrosis'].mean(),
            'hypertrophy': q['hypertrophy'].mean(),
            'proliferation': q['proliferation'].mean(),
            'COL1A1': q['COL1A1'].mean(),
            'COL2A1': q['COL2A1'].mean(),
            'COL10A1': q['COL10A1'].mean(),
            'MMP13': q['MMP13'].mean(),
            'ADAMTS5': q['ADAMTS5'].mean(),
            'PTPRC': q['PTPRC'].mean(),
            'CD68': q['CD68'].mean(),
        })
    cluster_table = pd.DataFrame(rows)
    cluster_table.to_csv(OUT / 'gse104782_cluster_summary.csv', index=False)

    marker_genes = ['COL1A1', 'COL1A2', 'COL3A1', 'COL2A1', 'COL10A1', 'MMP13',
                    'ADAMTS5', 'ACAN', 'PRG4', 'SOX9', 'RUNX2', 'MKI67', 'TOP2A',
                    'CTSS', 'CTSB', 'CTSD', 'CTSK', 'CTSL', 'PTPRC', 'CD68', 'CHI3L1']
    marker_table = lab.groupby('Cluster', observed=True)[marker_genes].mean()
    marker_table.to_csv(OUT / 'gse104782_marker_means.csv')

    # Patient-level paired comparisons: each patient versus its own HomC cells.
    patient_cluster = (
        lab.groupby(['patient', 'Cluster'], observed=True)
        .agg(n=('CTSS_pos', 'size'), pos_rate=('CTSS_pos', 'mean'), ctss=('CTSS', 'mean'),
             degrade=('ecm_degradation_broad', 'mean'))
        .reset_index()
    )
    patient_cluster.to_csv(OUT / 'gse104782_patient_cluster.csv', index=False)

    comparisons = []
    for cluster in cluster_order:
        if cluster == 'HomC':
            continue
        a = patient_cluster[patient_cluster['Cluster'] == cluster].set_index('patient')
        b = patient_cluster[patient_cluster['Cluster'] == 'HomC'].set_index('patient')
        joined = a.join(b, lsuffix='_cluster', rsuffix='_HomC', how='inner')
        if len(joined) >= 4:
            d_rate = (joined['pos_rate_cluster'] - joined['pos_rate_HomC']) * 100
            d_expr = joined['ctss_cluster'] - joined['ctss_HomC']
            try:
                p_rate = stats.wilcoxon(d_rate, alternative='two-sided').pvalue
            except Exception:
                p_rate = np.nan
            try:
                p_expr = stats.wilcoxon(d_expr, alternative='two-sided').pvalue
            except Exception:
                p_expr = np.nan
            comparisons.append({
                'cluster': cluster,
                'paired_patients': len(joined),
                'mean_delta_detection_pct_points': d_rate.mean(),
                'median_delta_detection_pct_points': d_rate.median(),
                'patients_with_higher_detection': int((d_rate > 0).sum()),
                'wilcoxon_p_detection': p_rate,
                'mean_delta_CTSS_logCP10K': d_expr.mean(),
                'patients_with_higher_CTSS_expression': int((d_expr > 0).sum()),
                'wilcoxon_p_expression': p_expr,
            })
    comp_df = pd.DataFrame(comparisons)
    if len(comp_df):
        # Benjamini-Hochberg over cluster-versus-HomC tests.
        for col in ['wilcoxon_p_detection', 'wilcoxon_p_expression']:
            p = comp_df[col].to_numpy()
            order = np.argsort(p)
            bh = np.empty_like(p)
            running = 1.0
            for rank_rev, idx in enumerate(order[::-1]):
                rank = len(p) - rank_rev
                running = min(running, p[idx] * len(p) / rank)
                bh[idx] = running
            comp_df[col.replace('p_', 'q_')] = bh
    comp_df.to_csv(OUT / 'gse104782_cluster_vs_HomC.csv', index=False)

    # Cell-level fixed-effects models account for patient and cluster composition.
    lab['patient_c'] = lab['patient'].astype(str)
    lab['cluster_c'] = lab['Cluster'].astype(str)
    model_bin = smf.logit(
        'CTSS_pos ~ C(patient_c) + C(cluster_c, Treatment("HomC")) + log_library',
        data=lab,
    ).fit(disp=0, maxiter=200)
    bin_rows = []
    for name in model_bin.params.index:
        if name.startswith('C(cluster_c') or name == 'log_library':
            bin_rows.append({
                'term': name,
                'log_odds': model_bin.params[name],
                'odds_ratio': np.exp(model_bin.params[name]),
                'se': model_bin.bse[name],
                'p': model_bin.pvalues[name],
                'ci_low': np.exp(model_bin.conf_int().loc[name, 0]),
                'ci_high': np.exp(model_bin.conf_int().loc[name, 1]),
            })
    pd.DataFrame(bin_rows).to_csv(OUT / 'gse104782_logistic_patient_cluster.csv', index=False)

    model_lin = smf.ols(
        'CTSS ~ C(patient_c) + C(cluster_c, Treatment("HomC")) + log_library',
        data=lab,
    ).fit(cov_type='HC3')
    lin_rows = []
    for name in model_lin.params.index:
        if name.startswith('C(cluster_c') or name == 'log_library':
            lin_rows.append({
                'term': name,
                'coefficient': model_lin.params[name],
                'se_HC3': model_lin.bse[name],
                'p': model_lin.pvalues[name],
                'ci_low': model_lin.conf_int().loc[name, 0],
                'ci_high': model_lin.conf_int().loc[name, 1],
            })
    pd.DataFrame(lin_rows).to_csv(OUT / 'gse104782_linear_patient_cluster.csv', index=False)

    # Association between CTSS positivity and independently defined degradation program.
    score_model = smf.ols(
        'ecm_degradation_broad ~ CTSS_pos + log_library + C(patient_c) + C(cluster_c)',
        data=lab,
    ).fit(cov_type='HC3')
    small_model = smf.ols(
        'ecm_degradation_small ~ CTSS_pos + log_library + C(patient_c) + C(cluster_c)',
        data=lab,
    ).fit(cov_type='HC3')
    assoc = pd.DataFrame([
        {'outcome': 'ecm_degradation_broad', 'term': 'CTSS_pos',
         'coef': score_model.params['CTSS_pos'], 'se_HC3': score_model.bse['CTSS_pos'],
         'p': score_model.pvalues['CTSS_pos'], 'n': int(score_model.nobs),
         'r2': score_model.rsquared},
        {'outcome': 'ecm_degradation_small', 'term': 'CTSS_pos',
         'coef': small_model.params['CTSS_pos'], 'se_HC3': small_model.bse['CTSS_pos'],
         'p': small_model.pvalues['CTSS_pos'], 'n': int(small_model.nobs),
         'r2': small_model.rsquared},
    ])
    assoc.to_csv(OUT / 'gse104782_CTSS_score_associations.csv', index=False)

    # Within-patient scores among CTSS-positive versus CTSS-negative cells.
    pair_scores = []
    for patient, q in lab.groupby('patient'):
        pos = q[q['CTSS_pos'] == 1]
        neg = q[q['CTSS_pos'] == 0]
        if len(pos) >= 3 and len(neg) >= 3:
            pair_scores.append({
                'patient': patient,
                'n_pos': len(pos), 'n_neg': len(neg),
                'delta_degrade': pos['ecm_degradation_broad'].mean() - neg['ecm_degradation_broad'].mean(),
                'delta_degrade_small': pos['ecm_degradation_small'].mean() - neg['ecm_degradation_small'].mean(),
                'delta_inflammatory': pos['inflammatory_stress'].mean() - neg['inflammatory_stress'].mean(),
                'delta_matrix': pos['cartilage_matrix'].mean() - neg['cartilage_matrix'].mean(),
                'delta_proliferation': pos['proliferation'].mean() - neg['proliferation'].mean(),
            })
    ps = pd.DataFrame(pair_scores)
    ps.to_csv(OUT / 'gse104782_within_patient_scores.csv', index=False)
    within_tests = {}
    for col in ['delta_degrade', 'delta_degrade_small', 'delta_inflammatory', 'delta_matrix', 'delta_proliferation']:
        if len(ps):
            within_tests[col] = {
                'n_patients': len(ps),
                'mean_delta': ps[col].mean(),
                'median_delta': ps[col].median(),
                'patients_higher_in_CTSS_pos': int((ps[col] > 0).sum()),
                'wilcoxon_two_sided_p': stats.wilcoxon(ps[col]).pvalue,
            }

    # Immune co-expression check.
    immune_pos = lab[(lab['PTPRC'] > 0) | (lab['CD68'] > 0)]
    immune_neg = lab[(lab['PTPRC'] == 0) & (lab['CD68'] == 0)]
    immune_check = {
        'cells_any_PTPRC_or_CD68': int(len(immune_pos)),
        'CTSS_pos_pct_immune_marker_pos': float(100 * immune_pos['CTSS_pos'].mean()) if len(immune_pos) else None,
        'cells_neither_PTPRC_nor_CD68': int(len(immune_neg)),
        'CTSS_pos_pct_immune_marker_neg': float(100 * immune_neg['CTSS_pos'].mean()) if len(immune_neg) else None,
        'immune_marker_pos_percent_of_labeled_cells': float(100 * len(immune_pos) / len(lab)),
    }

    # Repeat the key associations after excluding every cell with either marker transcript.
    neg = immune_neg.copy()
    neg['patient_c'] = neg['patient'].astype(str)
    neg['cluster_c'] = neg['Cluster'].astype(str)
    neg_model = smf.ols(
        'ecm_degradation_broad ~ CTSS_pos + log_library + C(patient_c) + C(cluster_c)',
        data=neg,
    ).fit(cov_type='HC3')
    neg_small_model = smf.ols(
        'ecm_degradation_small ~ CTSS_pos + log_library + C(patient_c) + C(cluster_c)',
        data=neg,
    ).fit(cov_type='HC3')
    neg_logit = smf.logit(
        'CTSS_pos ~ C(patient_c) + C(cluster_c, Treatment("HomC")) + log_library',
        data=neg,
    ).fit(disp=0, maxiter=200)
    neg_cluster_rows = []
    for cluster in cluster_order:
        q = neg[neg['Cluster'] == cluster]
        neg_cluster_rows.append({
            'cluster': cluster,
            'marker_negative_cells': len(q),
            'CTSS_pos_pct': float(100 * q['CTSS_pos'].mean()) if len(q) else None,
        })
    marker_negative_sensitivity = {
        'cells': int(len(neg)),
        'broad_degradation_coef_CTSS_pos': float(neg_model.params['CTSS_pos']),
        'broad_degradation_se_HC3': float(neg_model.bse['CTSS_pos']),
        'broad_degradation_p_HC3': float(neg_model.pvalues['CTSS_pos']),
        'small_degradation_coef_CTSS_pos': float(neg_small_model.params['CTSS_pos']),
        'small_degradation_se_HC3': float(neg_small_model.bse['CTSS_pos']),
        'small_degradation_p_HC3': float(neg_small_model.pvalues['CTSS_pos']),
        'cluster_detection': neg_cluster_rows,
        'logistic_cluster_terms': {
            term: {
                'odds_ratio': float(np.exp(neg_logit.params[term])),
                'p': float(neg_logit.pvalues[term]),
            }
            for term in neg_logit.params.index
            if term.startswith('C(cluster_c')
        },
    }

    kw = stats.kruskal(*[lab.loc[lab['Cluster'] == c, 'CTSS'].to_numpy() for c in cluster_order])
    summary = {
        'dataset': 'GSE104782',
        'matrix_cells': n_cells,
        'matrix_genes': gene_count,
        'duplicate_gene_names': duplicate_genes[:20],
        'selected_genes_missing': genes_missing,
        'labeled_cells': int(len(lab)),
        'labeled_patients': int(lab['patient'].nunique()),
        'unlabeled_cells': int(len(meta) - len(lab)),
        'median_UMI_labeled': float(lab['library'].median()),
        'cluster_order': cluster_order,
        'panels': panels,
        'kruskal_all_clusters_H': float(kw.statistic),
        'kruskal_all_clusters_p': float(kw.pvalue),
        'immune_check': immune_check,
        'immune_marker_negative_sensitivity': marker_negative_sensitivity,
        'within_patient_CTSS_pos_vs_neg_scores': within_tests,
    }
    (OUT / 'gse104782_ctss_results.json').write_text(json.dumps(summary, indent=2))

    print('DATASET', summary['dataset'])
    print('matrix', n_cells, 'cells x', gene_count, 'genes; labeled', len(lab),
          'cells /', lab['patient'].nunique(), 'patients')
    print('missing selected genes', genes_missing)
    print('\nCLUSTER TABLE')
    cols = ['cluster', 'cells', 'patients', 'CTSS_pos_pct', 'CTSS_mean_logCP10K',
            'ecm_degradation_broad', 'inflammatory_stress', 'cartilage_matrix',
            'fibrosis', 'hypertrophy', 'proliferation', 'PTPRC', 'CD68']
    print(cluster_table[cols].to_string(index=False, float_format=lambda x: f'{x:.4f}'))
    print('\nCLUSTER VS HomC, patient paired')
    print(comp_df.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\nLOGISTIC PATIENT+CLUSTER FIXED EFFECTS')
    print(pd.DataFrame(bin_rows).to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\nASSOCIATION WITH ECM DEGRADATION SCORE')
    print(assoc.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\nWITHIN-PATIENT CTSS+ VS CTSS- SCORES')
    print(json.dumps(within_tests, indent=2))
    print('\nIMMUNE CHECK')
    print(json.dumps(immune_check, indent=2))
    print('\nIMMUNE MARKER-NEGATIVE SENSITIVITY')
    print(json.dumps(marker_negative_sensitivity, indent=2))


if __name__ == '__main__':
    main()
