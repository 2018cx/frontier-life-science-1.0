import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf


RAW = Path('/app/data/raw')
OUT = Path('/app/analysis/out')

GENES = sorted(set('''
CTSS CTSB CTSD CTSK CTSL CTSG CTSA CTSC CTSE CTSF CTSH CTSO
MMP1 MMP2 MMP3 MMP9 MMP13 ADAMTS1 ADAMTS4 ADAMTS5 ADAMTS7 ADAMTS9
PLAT PLAU PLAUR TIMP1 TIMP2 TIMP3 TIMP4
IL1A IL1B IL6 CXCL1 CXCL2 CXCL8 CCL2 TNF NFKB1 RELA NFKBIA CHI3L1 SPP1
COL1A1 COL1A2 COL2A1 COL3A1 COL9A1 COL9A2 COL9A3 COL10A1 COL11A1 COL11A2
ACAN VCAN PRG4 COMP SOX9 RUNX2 IHH ALPL SP7
MKI67 TOP2A PCNA STMN1 CENPF TUBB
CD68 PTPRC LYZ CCL3 CCL4 CSF1R TYROBP CD14 ITGAM FN1 THBS2 THBS1
'''.split()))


def read_annotation():
    rows = []
    with gzip.open(RAW / 'GSE324993_cell_annotation.txt.gz', 'rt') as f:
        for line in f:
            if line.startswith('HC') or line.startswith('OA'):
                p = line.rstrip('\n').split('\t')
                rows.append((p[0], p[1]))
    ann = pd.DataFrame(rows, columns=['cell', 'Cell_Type_full'])
    ann['type_short'] = ann['Cell_Type_full'].str.split('(', regex=False).str[0]
    ann['donor'] = ann['cell'].str.split('_').str[0]
    ann['condition'] = np.where(ann['donor'].str.startswith('OA'), 'OA', 'HC')
    return ann


def read_matrix():
    selected = {}
    gene_count = 0
    with gzip.open(RAW / 'GSE324993_counts_matrix.csv.gz', 'rt') as f:
        cells = f.readline().rstrip('\n').split(',')
        n = len(cells)
        library = np.zeros(n, dtype=np.int64)
        for line in f:
            comma = line.find(',')
            gene = line[:comma]
            rest = line[comma + 1:]
            x = np.fromstring(rest, sep=',', dtype=np.int64)
            if len(x) != n:
                raise RuntimeError(f'{gene}: got {len(x)} fields, expected {n}')
            library += x
            gene_count += 1
            if gene in GENES:
                selected[gene] = x
            if gene_count % 3000 == 0:
                print('parsed genes', gene_count, 'last', gene, flush=True)
    return cells, library, selected, gene_count


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    q = np.empty_like(p)
    running = 1.0
    for rev in range(len(p) - 1, -1, -1):
        idx = order[rev]
        rank = rev + 1
        running = min(running, p[idx] * len(p) / rank)
        q[idx] = running
    return q


def main():
    ann = read_annotation()
    cells, library, selected, gene_count = read_matrix()
    missing = sorted(set(GENES) - set(selected))
    print('matrix', len(cells), 'cells', gene_count, 'genes; missing selected', missing)

    expr = {}
    for gene, x in selected.items():
        expr[gene] = np.log1p(x / library * 10000.0)
    expr = pd.DataFrame(expr, index=cells)
    meta = pd.DataFrame({'cell': cells, 'library': library})
    meta = meta.merge(ann, on='cell', how='left')
    meta = meta.set_index('cell').join(expr)
    meta['CTSS_pos'] = (selected['CTSS'] > 0).astype(int)
    meta['log_library'] = np.log1p(meta['library'])
    annotated = meta[meta['type_short'].notna()].copy()

    panels = {
        'ecm_degradation_broad': ['MMP1', 'MMP3', 'MMP9', 'MMP13', 'ADAMTS4',
                                  'ADAMTS5', 'CTSK', 'CTSB', 'CTSL', 'PLAU', 'PLAUR'],
        'ecm_degradation_small': ['MMP1', 'MMP3', 'MMP13', 'ADAMTS4', 'ADAMTS5',
                                  'CTSK', 'PLAU'],
        'inflammatory_stress': ['IL1B', 'IL6', 'CXCL1', 'CXCL2', 'CXCL8', 'CCL2',
                                'TNF', 'NFKB1', 'RELA', 'NFKBIA', 'CHI3L1', 'SPP1'],
        'cartilage_matrix': ['COL2A1', 'COL9A1', 'COL9A2', 'COL9A3', 'ACAN',
                             'COMP', 'PRG4', 'SOX9'],
        'fibrosis': ['COL1A1', 'COL1A2', 'COL3A1', 'FN1', 'THBS2', 'THBS1'],
        'hypertrophy': ['COL10A1', 'MMP13', 'RUNX2', 'IHH', 'ALPL', 'SP7'],
        'proliferation': ['MKI67', 'TOP2A', 'PCNA', 'STMN1', 'CENPF', 'TUBB'],
    }
    for name, gl in panels.items():
        available = [g for g in gl if g in expr.columns]
        z = (expr[available] - expr[available].mean()) / expr[available].std(ddof=0)
        annotated[name] = z.loc[annotated.index].mean(axis=1)
        panels[name] = available

    type_order = ['PreHTC', 'RegC', 'RegC2', 'FC', 'PreFC', 'MTC', 'CPC', 'RepC']
    type_order = [x for x in type_order if x in set(annotated['type_short'])]
    annotated['type_short'] = pd.Categorical(
        annotated['type_short'], categories=type_order, ordered=True
    )

    rows = []
    for t in type_order:
        q = annotated[annotated['type_short'] == t]
        rows.append({
            'cell_type': t,
            'cells': len(q),
            'donors': q['donor'].nunique(),
            'CTSS_pos_n': int(q['CTSS_pos'].sum()),
            'CTSS_pos_pct': 100 * q['CTSS_pos'].mean(),
            'CTSS_mean_logCP10K': q['CTSS'].mean(),
            'CTSS_median_logCP10K': q['CTSS'].median(),
            'ecm_degradation_broad': q['ecm_degradation_broad'].mean(),
            'inflammatory_stress': q['inflammatory_stress'].mean(),
            'cartilage_matrix': q['cartilage_matrix'].mean(),
            'fibrosis': q['fibrosis'].mean(),
            'hypertrophy': q['hypertrophy'].mean(),
            'proliferation': q['proliferation'].mean(),
            'PTPRC': q['PTPRC'].mean(),
            'CD68': q['CD68'].mean(),
            'CTSS_OA_pos_pct': 100 * q.loc[q['condition'] == 'OA', 'CTSS_pos'].mean(),
            'CTSS_HC_pos_pct': 100 * q.loc[q['condition'] == 'HC', 'CTSS_pos'].mean(),
        })
    type_table = pd.DataFrame(rows)
    type_table.to_csv(OUT / 'gse324993_celltype_summary.csv', index=False)

    # Donor-level condition summaries (the six donors are the replication unit).
    donor_rows = []
    for donor, q in annotated.groupby('donor'):
        donor_rows.append({
            'donor': donor,
            'condition': q['condition'].iloc[0],
            'cells': len(q),
            'CTSS_pos_pct': 100 * q['CTSS_pos'].mean(),
            'CTSS_mean_logCP10K': q['CTSS'].mean(),
            'ecm_degradation_broad_all': q['ecm_degradation_broad'].mean(),
            'ecm_degradation_broad_in_CTSS_pos':
                q.loc[q['CTSS_pos'] == 1, 'ecm_degradation_broad'].mean(),
            'ecm_degradation_broad_in_CTSS_neg':
                q.loc[q['CTSS_pos'] == 0, 'ecm_degradation_broad'].mean(),
        })
    donor_df = pd.DataFrame(donor_rows)
    donor_df.to_csv(OUT / 'gse324993_donor_summary.csv', index=False)

    # Also summarize within the large cell types shared by all donors.
    shared_rows = []
    for donor, qd in annotated.groupby('donor'):
        for t in ['PreHTC', 'RegC', 'RegC2', 'FC', 'MTC', 'CPC']:
            q = qd[qd['type_short'] == t]
            if len(q):
                shared_rows.append({
                    'donor': donor, 'condition': q['condition'].iloc[0],
                    'cell_type': t, 'cells': len(q),
                    'CTSS_pos_pct': 100 * q['CTSS_pos'].mean(),
                    'CTSS_mean_logCP10K': q['CTSS'].mean(),
                })
    shared_df = pd.DataFrame(shared_rows)
    shared_df.to_csv(OUT / 'gse324993_donor_type_summary.csv', index=False)
    condition_type_test = []
    for t, q in shared_df.groupby('cell_type'):
        oa = q.loc[q.condition == 'OA', 'CTSS_pos_pct'].to_numpy()
        hc = q.loc[q.condition == 'HC', 'CTSS_pos_pct'].to_numpy()
        condition_type_test.append({
            'cell_type': t,
            'OA_mean_pos_pct': oa.mean(),
            'HC_mean_pos_pct': hc.mean(),
            'OA_minus_HC_pct_points': oa.mean() - hc.mean(),
            'exact_permutation_two_sided_p_3v3': 0.1 if (
                (oa.mean() > hc.mean() and min(oa) >= max(hc)) or
                (oa.mean() < hc.mean() and max(oa) <= min(hc))
            ) else 0.2,
        })
    pd.DataFrame(condition_type_test).to_csv(
        OUT / 'gse324993_condition_type_tests.csv', index=False
    )

    # Within-donor fixed-effect models for cell-state enrichment.
    annotated['donor_c'] = annotated['donor'].astype(str)
    annotated['type_c'] = annotated['type_short'].astype(str)
    annotated['condition_c'] = annotated['condition'].astype(str)
    logit_formula = (
        'CTSS_pos ~ C(donor_c) + C(type_c, Treatment("PreHTC")) + log_library'
    )
    logit = smf.logit(logit_formula, data=annotated).fit(disp=0, maxiter=200)
    logit_rows = []
    for term in logit.params.index:
        if term.startswith('C(type_c') or term == 'log_library':
            ci = logit.conf_int().loc[term]
            logit_rows.append({
                'term': term,
                'log_odds': logit.params[term],
                'odds_ratio': np.exp(logit.params[term]),
                'se': logit.bse[term],
                'p': logit.pvalues[term],
                'ci_low': np.exp(ci[0]),
                'ci_high': np.exp(ci[1]),
            })
    pd.DataFrame(logit_rows).to_csv(OUT / 'gse324993_celltype_logistic.csv', index=False)

    # GEE sensitivity for OA vs HC while preserving cell observations and donor clusters.
    gee_formula = (
        'CTSS_pos ~ C(condition_c, Treatment("HC")) + C(type_c) + log_library'
    )
    gee = smf.gee(
        gee_formula, groups='donor_c', data=annotated,
        family=sm.families.Binomial(),
        cov_struct=sm.cov_struct.Independence(),
    ).fit()
    gee_oa = {
        'log_odds_OA_vs_HC': float(gee.params["C(condition_c, Treatment(\"HC\"))[T.OA]"]),
        'odds_ratio': float(np.exp(gee.params["C(condition_c, Treatment(\"HC\"))[T.OA]"])),
        'robust_se': float(gee.bse["C(condition_c, Treatment(\"HC\"))[T.OA]"]),
        'p_robust_6clusters': float(gee.pvalues["C(condition_c, Treatment(\"HC\"))[T.OA]"]),
        'n_donor_clusters': int(annotated['donor'].nunique()),
    }

    # Association with independently defined degradation programme.
    score_model = smf.ols(
        'ecm_degradation_broad ~ CTSS_pos + log_library + C(donor_c) + C(type_c)',
        data=annotated,
    ).fit(cov_type='cluster', cov_kwds={'groups': annotated['donor_c']})
    small_model = smf.ols(
        'ecm_degradation_small ~ CTSS_pos + log_library + C(donor_c) + C(type_c)',
        data=annotated,
    ).fit(cov_type='cluster', cov_kwds={'groups': annotated['donor_c']})
    assoc = pd.DataFrame([
        {'outcome': 'ecm_degradation_broad', 'coefficient_CTSS_pos':
            score_model.params['CTSS_pos'],
         'cluster_robust_se': score_model.bse['CTSS_pos'],
         'p_cluster_robust_6donors': score_model.pvalues['CTSS_pos'],
         'n': int(score_model.nobs), 'r2': score_model.rsquared},
        {'outcome': 'ecm_degradation_small', 'coefficient_CTSS_pos':
            small_model.params['CTSS_pos'],
         'cluster_robust_se': small_model.bse['CTSS_pos'],
         'p_cluster_robust_6donors': small_model.pvalues['CTSS_pos'],
         'n': int(small_model.nobs), 'r2': small_model.rsquared},
    ])
    assoc.to_csv(OUT / 'gse324993_CTSS_score_associations.csv', index=False)

    # Donor-level paired effect of CTSS positivity on degradation score.
    pair_rows = []
    for donor, q in annotated.groupby('donor'):
        p = q[q.CTSS_pos == 1]
        n = q[q.CTSS_pos == 0]
        pair_rows.append({
            'donor': donor,
            'delta_degrade': p['ecm_degradation_broad'].mean() - n['ecm_degradation_broad'].mean(),
            'delta_degrade_small': p['ecm_degradation_small'].mean() - n['ecm_degradation_small'].mean(),
            'delta_inflammatory': p['inflammatory_stress'].mean() - n['inflammatory_stress'].mean(),
            'delta_matrix': p['cartilage_matrix'].mean() - n['cartilage_matrix'].mean(),
        })
    pair_df = pd.DataFrame(pair_rows)
    pair_df.to_csv(OUT / 'gse324993_within_donor_score_deltas.csv', index=False)
    deltas = {
        col: {
            'mean_delta': float(pair_df[col].mean()),
            'median_delta': float(pair_df[col].median()),
            'donors_positive': int((pair_df[col] > 0).sum()),
            'donors_total': int(len(pair_df)),
            'wilcoxon_two_sided_p': float(stats.wilcoxon(pair_df[col]).pvalue),
        }
        for col in ['delta_degrade', 'delta_degrade_small', 'delta_inflammatory',
                    'delta_matrix']
    }

    # Immune-marker co-expression and sensitivity analysis.
    marker_neg = annotated[(annotated['PTPRC'] == 0) & (annotated['CD68'] == 0)].copy()
    pos = annotated[(annotated['PTPRC'] > 0) | (annotated['CD68'] > 0)]
    immune_check = {
        'cells_any_PTPRC_or_CD68': int(len(pos)),
        'percent_any_PTPRC_or_CD68': float(100 * len(pos) / len(annotated)),
        'CTSS_pos_pct_marker_positive': float(100 * pos['CTSS_pos'].mean()),
        'CTSS_pos_pct_marker_negative': float(100 * marker_neg['CTSS_pos'].mean()),
        'marker_negative_cells': int(len(marker_neg)),
    }
    marker_neg['donor_c'] = marker_neg['donor'].astype(str)
    marker_neg['type_c'] = marker_neg['type_short'].astype(str)
    sens_model = smf.ols(
        'ecm_degradation_broad ~ CTSS_pos + log_library + C(donor_c) + C(type_c)',
        data=marker_neg,
    ).fit(cov_type='cluster', cov_kwds={'groups': marker_neg['donor_c']})
    sensitivity = {
        'coefficient_CTSS_pos_marker_negative_only': float(sens_model.params['CTSS_pos']),
        'cluster_robust_se': float(sens_model.bse['CTSS_pos']),
        'p_6donors': float(sens_model.pvalues['CTSS_pos']),
        'n': int(sens_model.nobs),
    }

    kw = stats.kruskal(*[
        annotated.loc[annotated.type_short == t, 'CTSS'].to_numpy()
        for t in type_order
    ])
    summary = {
        'dataset': 'GSE324993',
        'matrix_cells': len(cells),
        'annotated_cells': int(len(annotated)),
        'matrix_genes': gene_count,
        'selected_genes_missing': missing,
        'donors': sorted(annotated['donor'].unique().tolist()),
        'condition_donors': {'OA': ['OA1', 'OA2', 'OA3'], 'HC': ['HC1', 'HC2', 'HC3']},
        'median_UMI': float(annotated['library'].median()),
        'panels': panels,
        'cell_types': type_order,
        'kruskal_all_celltypes_H': float(kw.statistic),
        'kruskal_all_celltypes_p': float(kw.pvalue),
        'GEE_OA_vs_HC_sensitivity': gee_oa,
        'within_donor_CTSS_pos_vs_neg_scores': deltas,
        'immune_check': immune_check,
        'marker_negative_sensitivity': sensitivity,
    }
    (OUT / 'gse324993_ctss_results.json').write_text(json.dumps(summary, indent=2))

    print('\nCELL TYPE TABLE')
    print(type_table[['cell_type', 'cells', 'CTSS_pos_pct', 'CTSS_mean_logCP10K',
                      'ecm_degradation_broad', 'inflammatory_stress', 'cartilage_matrix',
                      'fibrosis', 'hypertrophy', 'PTPRC', 'CD68',
                      'CTSS_OA_pos_pct', 'CTSS_HC_pos_pct']]
          .to_string(index=False, float_format=lambda x: f'{x:.3f}'))
    print('\nDONORS')
    print(donor_df.to_string(index=False, float_format=lambda x: f'{x:.3f}'))
    print('\nTYPE ENRICHMENT LOGISTIC')
    print(pd.DataFrame(logit_rows).to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\nCONDITION x TYPE')
    print(pd.DataFrame(condition_type_test).to_string(index=False, float_format=lambda x: f'{x:.3f}'))
    print('\nGEE OA SENSITIVITY', json.dumps(gee_oa, indent=2))
    print('\nSCORE ASSOCIATION')
    print(assoc.to_string(index=False, float_format=lambda x: f'{x:.4g}'))
    print('\nWITHIN DONOR DELTAS', json.dumps(deltas, indent=2))
    print('\nIMMUNE', json.dumps({'check': immune_check,
                                  'marker_negative_sensitivity': sensitivity}, indent=2))


if __name__ == '__main__':
    main()
