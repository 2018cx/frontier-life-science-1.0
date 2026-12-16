#!/usr/bin/env python3
"""Reanalyze the PRIDE PXD005336 baricitinib Kinobead dose series."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import curve_fit
from scipy.stats import f as f_dist, t as t_dist

ROOT = Path('/app/analysis')
PG = ROOT / 'raw/pride/Baricitinib_txt/proteinGroups.txt'
PEP = ROOT / 'raw/pride/Baricitinib_txt/peptides.txt'
SUPP = ROOT / 'raw/pride/Baricitinib_supplement_final.csv'
OUT = ROOT / 'tables'
FIG = ROOT / 'figures'
OUT.mkdir(exist_ok=True)
FIG.mkdir(exist_ok=True)

DOSE_COLUMNS = [
    ('DMSO', 0.0), ('3nM', 3.0), ('10nM', 10.0), ('30nM', 30.0),
    ('100nM', 100.0), ('300nM', 300.0), ('1000nM', 1000.0),
    ('3000nM', 3000.0), ('30000nM', 30000.0),
]
X = np.array([d for _, d in DOSE_COLUMNS], dtype=float)
SUPPLEMENT_LABELS = {
    'DMSO': 'DMSO', '3nM': '3 nM', '10nM': '10 nM', '30nM': '30 nM',
    '100nM': '100 nM', '300nM': '300 nM', '1000nM': '1000 nM',
    '3000nM': '3000 nM', '30000nM': '30000 nM',
}


def model_4pl(x, bottom, top, log_ic50, hill):
    ic50 = np.exp(log_ic50)
    return bottom + (top - bottom) / (1 + (x / ic50) ** hill)


def model_3pl(x, bottom, log_ic50, hill):
    ic50 = np.exp(log_ic50)
    return bottom + (1 - bottom) / (1 + (x / ic50) ** hill)


def bh(p):
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / np.arange(1, len(pv) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    restored = np.empty_like(ranked)
    restored[order] = np.clip(ranked, 0, 1)
    q[ok] = restored
    return q


def fit_aak1(y):
    # Full four-parameter fit.
    p0 = [0.05, 1.0, math.log(70), 1.0]
    bounds = ([0, 0.5, math.log(0.01), 0.05], [1.5, 1.5, math.log(1e7), 10])
    popt, pcov = curve_fit(model_4pl, X, y, p0=p0, bounds=bounds, maxfev=100000)
    pred = model_4pl(X, *popt)
    sse = float(np.sum((y - pred) ** 2))
    sse0 = float(np.sum((y - y.mean()) ** 2))
    n = len(y)
    k = 4
    r2 = 1 - sse / sse0
    fstat = ((sse0 - sse) / (k - 1)) / (sse / (n - k))
    fp = float(f_dist.sf(fstat, k - 1, n - k))
    se = np.sqrt(np.diag(pcov))
    tcrit = float(t_dist.ppf(0.975, n - k))
    log_ci = [popt[2] - tcrit * se[2], popt[2] + tcrit * se[2]]
    aic = n * math.log(sse / n) + 2 * k
    bic = n * math.log(sse / n) + k * math.log(n)

    # Parsimonious three-parameter fit with the DMSO-normalized top fixed at 1.
    p0_3 = [0.05, math.log(70), 1.0]
    bounds_3 = ([0, math.log(0.01), 0.05], [1.5, math.log(1e7), 10])
    popt3, pcov3 = curve_fit(model_3pl, X, y, p0=p0_3, bounds=bounds_3, maxfev=100000)
    pred3 = model_3pl(X, *popt3)
    sse3 = float(np.sum((y - pred3) ** 2))
    r2_3 = 1 - sse3 / sse0
    fstat3 = ((sse0 - sse3) / (3 - 1)) / (sse3 / (n - 3))
    fp3 = float(f_dist.sf(fstat3, 2, n - 3))
    se3 = np.sqrt(np.diag(pcov3))
    tcrit3 = float(t_dist.ppf(0.975, n - 3))
    log_ci3 = [popt3[1] - tcrit3 * se3[1], popt3[1] + tcrit3 * se3[1]]
    aic3 = n * math.log(sse3 / n) + 2 * 3
    bic3 = n * math.log(sse3 / n) + 3 * math.log(n)
    nested_f = ((sse3 - sse) / 1) / (sse / (n - 4))
    nested_p = float(f_dist.sf(nested_f, 1, n - 4))

    return {
        'four_parameter': {
            'bottom': float(popt[0]), 'top': float(popt[1]),
            'ic50_nM': float(np.exp(popt[2])), 'hill': float(popt[3]),
            'ic50_ci95_nM': [float(np.exp(v)) for v in log_ci],
            'r2': r2, 'rmse': math.sqrt(sse / n), 'f_stat_vs_constant': fstat,
            'p_vs_constant': fp, 'aic': aic, 'bic': bic,
            'predicted': pred.tolist(), 'residuals': (y - pred).tolist(),
        },
        'three_parameter_top_fixed_1': {
            'bottom': float(popt3[0]), 'ic50_nM': float(np.exp(popt3[1])),
            'hill': float(popt3[2]),
            'ic50_ci95_nM': [float(np.exp(v)) for v in log_ci3],
            'r2': r2_3, 'rmse': math.sqrt(sse3 / n),
            'f_stat_vs_constant': fstat3, 'p_vs_constant': fp3,
            'aic': aic3, 'bic': bic3,
            'predicted': pred3.tolist(), 'residuals': (y - pred3).tolist(),
        },
        'four_vs_three_parameter': {
            'f_stat': nested_f, 'p_value': nested_p,
            'delta_aic_four_minus_three': aic - aic3,
            'delta_bic_four_minus_three': bic - bic3,
        },
    }


def screen_wide_fits(pg):
    rows = []
    lfq_cols = [f'LFQ intensity {name}' for name, _ in DOSE_COLUMNS]
    for idx, row in pg.iterrows():
        values = row[lfq_cols].to_numpy(dtype=float)
        if not np.isfinite(values).all() or (values <= 0).any():
            continue
        y = values / values[0]
        try:
            popt, _ = curve_fit(
                model_3pl, X, y,
                p0=[float(np.clip(y.min(), 0, 1.4)), math.log(100), 1.0],
                bounds=([0, math.log(0.01), 0.05], [1.5, math.log(1e7), 10]),
                maxfev=20000,
            )
        except Exception:
            continue
        pred = model_3pl(X, *popt)
        sse = float(np.sum((y - pred) ** 2))
        sse0 = float(np.sum((y - y.mean()) ** 2))
        if sse0 <= 0:
            continue
        fstat = ((sse0 - sse) / 2) / (sse / 6)
        p = float(f_dist.sf(fstat, 2, 6))
        rows.append({
            'protein_group_index': int(idx),
            'protein_ids': row['Protein IDs'],
            'gene_names': row['Gene names'],
            'protein_names': row['Protein names'],
            'n_peptides': int(row['Peptides']),
            'n_unique_peptides': int(row['Unique peptides']),
            'sequence_coverage_percent': float(row['Sequence coverage [%]']),
            'bottom': float(popt[0]),
            'ic50_nM': float(np.exp(popt[1])),
            'hill': float(popt[2]),
            'r2': 1 - sse / sse0,
            'f_stat_vs_constant': fstat,
            'p_vs_constant': p,
            'lfq_dmso': float(values[0]),
            'relative_3nM': float(y[1]),
            'relative_10nM': float(y[2]),
            'relative_30nM': float(y[3]),
            'relative_100nM': float(y[4]),
            'relative_300nM': float(y[5]),
            'relative_1000nM': float(y[6]),
            'relative_3000nM': float(y[7]),
            'relative_30000nM': float(y[8]),
        })
    result = pd.DataFrame(rows)
    result['q_vs_constant'] = bh(result['p_vs_constant'].to_numpy())
    result['rank_ic50'] = result['ic50_nM'].rank(method='min').astype(int)
    return result


def main():
    pg = pd.read_csv(PG, sep='\t', low_memory=False)
    peptides = pd.read_csv(PEP, sep='\t', low_memory=False)
    supp = pd.read_csv(SUPP)
    gene_split = pg['Gene names'].astype(str).str.split(';')
    aak_rows = pg[gene_split.apply(lambda values: 'AAK1' in values)]
    if len(aak_rows) != 1:
        raise RuntimeError(f'Expected one AAK1 protein group, found {len(aak_rows)}')
    aak = aak_rows.iloc[0]
    lfq_cols = [f'LFQ intensity {name}' for name, _ in DOSE_COLUMNS]
    lfq = aak[lfq_cols].to_numpy(dtype=float)
    relative = lfq / lfq[0]
    supp_aak = supp[supp['Gene Name'] == 'AAK1']
    if len(supp_aak) != 1:
        raise RuntimeError('Expected one AAK1 row in supplement')
    supp_relative = supp_aak[
        [f"Relative Intensity {SUPPLEMENT_LABELS[name]}" for name, _ in DOSE_COLUMNS]
    ].iloc[0].to_numpy(dtype=float)
    max_difference = float(np.max(np.abs(relative - supp_relative)))

    fit = fit_aak1(relative)
    screen = screen_wide_fits(pg)
    screen.to_csv(OUT / 'baricitinib_kinobead_screenwide_3pl.tsv', sep='\t', index=False)
    aak_screen = screen[screen['gene_names'].astype(str).str.split(';').apply(lambda v: 'AAK1' in v)]
    if len(aak_screen) != 1:
        raise RuntimeError(f'Expected one AAK1 screen-wide fit, found {len(aak_screen)}')
    significant = screen[(screen['q_vs_constant'] < 0.05) & (screen['r2'] >= 0.8)].copy()
    significant['rank_ic50_among_significant'] = significant['ic50_nM'].rank(method='min').astype(int)
    aak_sig = significant[significant['gene_names'].astype(str).str.split(';').apply(lambda v: 'AAK1' in v)]

    pep_mask = peptides['Gene names'].astype(str).str.split(';').apply(lambda v: 'AAK1' in v)
    aak_peptides = peptides[pep_mask].copy()
    unique_peptides = aak_peptides[aak_peptides['Unique (Proteins)'] == 'yes'].copy()
    intensity_cols = [f'Intensity {name}' for name, _ in DOSE_COLUMNS]
    peptide_detection = {
        name: int((unique_peptides[f'Intensity {name}'] > 0).sum())
        for name, _ in DOSE_COLUMNS
    }
    shared_ratios = {}
    for name in ['100nM', '1000nM', '3000nM', '30000nM']:
        dmso = unique_peptides['Intensity DMSO']
        treated = unique_peptides[f'Intensity {name}']
        both = (dmso > 0) & (treated > 0)
        shared_ratios[name] = {
            'n_detected_in_both': int(both.sum()),
            'median_treated_to_dmso': float((treated[both] / dmso[both]).median()) if both.any() else None,
            'n_dmso_peptides': int((dmso > 0).sum()),
            'n_treated_peptides': int((treated > 0).sum()),
        }

    result = {
        'source': {
            'pride_accession': 'PXD005336',
            'experiment': 'Kinobead competition in a four-human-cell-line lysate mix',
            'baricitinib_raw_files': 10,
            'dose_points': len(DOSE_COLUMNS),
            'replicates_per_dose': 1,
            'protein_group_file': str(PG),
            'peptide_file': str(PEP),
        },
        'aak1_protein_group': {
            'protein_ids': aak['Protein IDs'],
            'majority_protein_ids': aak['Majority protein IDs'],
            'protein_name': aak['Protein names'],
            'gene_name': aak['Gene names'],
            'number_of_proteins': int(aak['Number of proteins']),
            'peptides': int(aak['Peptides']),
            'unique_peptides': int(aak['Unique peptides']),
            'sequence_coverage_percent': float(aak['Sequence coverage [%]']),
            'score': float(aak['Score']),
            'q_value_reported': float(aak['Q-value']),
            'reverse': None if pd.isna(aak['Reverse']) else bool(aak['Reverse']),
            'potential_contaminant': None if pd.isna(aak['Potential contaminant']) else bool(aak['Potential contaminant']),
            'only_identified_by_site': None if pd.isna(aak['Only identified by site']) else bool(aak['Only identified by site']),
            'msms_count_dmso': int(aak['MS/MS Count DMSO']),
            'peptide_counts_by_dose': {
                name: int(aak[f'Peptides {name}']) for name, _ in DOSE_COLUMNS
            },
            'lfq_intensity_by_dose': {name: float(aak[f'LFQ intensity {name}']) for name, _ in DOSE_COLUMNS},
            'relative_lfq_by_dose': {name: float(value) for (name, _), value in zip(DOSE_COLUMNS, relative)},
            'max_abs_difference_vs_supplement_relative_values': max_difference,
        },
        'curve_fit': fit,
        'screen_wide_complete_curve_analysis': {
            'protein_groups_with_all_nine_lfq_values': int(len(screen)),
            'significant_q_lt_0_05_and_r2_ge_0_8': int(len(significant)),
            'aak1': aak_screen.iloc[0].to_dict(),
            'aak1_rank_by_ic50_among_significant': None if aak_sig.empty else int(aak_sig.iloc[0]['rank_ic50_among_significant']),
            'aak1_rank_by_ic50_all_complete_curves': int(aak_screen.iloc[0]['rank_ic50']),
        },
        'aak1_unique_peptide_analysis': {
            'aak1_peptide_rows': int(len(aak_peptides)),
            'unique_to_AAK1_protein': int(len(unique_peptides)),
            'detected_unique_peptides_by_dose': peptide_detection,
            'shared_peptide_intensity_ratios': shared_ratios,
        },
        'processed_table_values_for_context_only': {
            'provided_ec50_nM': float(supp_aak.iloc[0]['EC50']),
            'provided_ec50_standard_error_nM': float(supp_aak.iloc[0]['EC50 Standard Error']),
            'provided_correction_factor': float(supp_aak.iloc[0]['Correction Factor']),
            'provided_apparent_kd_nM': float(supp_aak.iloc[0]['Apparent Kd']),
            'provided_r2': float(supp_aak.iloc[0]['R2']),
            'provided_target_classification': str(supp_aak.iloc[0]['Target Classification']),
        },
    }
    (OUT / 'baricitinib_aak1_binding.json').write_text(json.dumps(result, indent=2))

    curve = pd.DataFrame({
        'dose': [name for name, _ in DOSE_COLUMNS],
        'concentration_nM': X,
        'lfq_intensity': lfq,
        'relative_lfq': relative,
        'fit_4pl': fit['four_parameter']['predicted'],
        'fit_3pl': fit['three_parameter_top_fixed_1']['predicted'],
    })
    curve.to_csv(OUT / 'baricitinib_aak1_curve.tsv', sep='\t', index=False)

    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.2, 4.8))
    positive_x = np.where(X == 0, 0.3, X)
    ax.plot(positive_x, relative, 'o', color='#1b5e20', label='AAK1 LFQ / DMSO')
    grid = np.concatenate([[0], np.geomspace(0.3, 30000, 400)])
    grid_plot = np.where(grid == 0, 0.3, grid)
    ax.plot(grid_plot, model_4pl(grid, *[fit['four_parameter'][k] for k in ['bottom','top']] + [math.log(fit['four_parameter']['ic50_nM']), fit['four_parameter']['hill']]), color='#1b5e20')
    ax.set_xscale('log')
    ax.set_xlabel('Baricitinib concentration (nM; DMSO plotted at 0.3 nM)')
    ax.set_ylabel('AAK1 LFQ intensity relative to DMSO')
    ax.set_title('AAK1 competition from Kinobeads (PXD005336)')
    ax.set_ylim(-0.03, 1.25)
    ax.grid(alpha=0.25, which='both')
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(FIG / 'aak1_baricitinib_dose_response.png', dpi=180)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
