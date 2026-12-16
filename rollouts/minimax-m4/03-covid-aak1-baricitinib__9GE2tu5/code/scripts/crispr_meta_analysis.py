#!/usr/bin/env python3
"""Calibrate controlled CRISPR contrasts and combine evidence by study."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2, norm

ROOT = Path('/app/analysis')
TABLES = ROOT / 'tables/crispr'
CONTRASTS = [
    'GSE178699_VERO', 'GSE178699_HUH7', 'GSE178699_CALU3',
    'GSE178699_CACO2', 'GSE178699_HEK293', 'GSE162038_HUH75',
    'GSE197962_CALU3_POOLED', 'GSE209750_A549', 'GSE335103_H23',
]
STUDY_MAP = {
    'GSE178699_VERO': 'GSE178699', 'GSE178699_HUH7': 'GSE178699',
    'GSE178699_CALU3': 'GSE178699', 'GSE178699_CACO2': 'GSE178699',
    'GSE178699_HEK293': 'GSE178699', 'GSE162038_HUH75': 'GSE162038',
    'GSE197962_CALU3_POOLED': 'GSE197962', 'GSE209750_A549': 'GSE209750',
    'GSE335103_H23': 'GSE335103',
}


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


def run_diagnostics():
    values = {}
    for path in TABLES.glob('*_run.json'):
        if path.name.endswith('_simple_run.json'):
            continue
        run = json.loads(path.read_text())
        for contrast in run['contrasts']:
            values[contrast['contrast']] = contrast
    return values


def random_effects(y, v):
    y = np.asarray(y, float)
    v = np.asarray(v, float)
    w = 1 / v
    fixed = np.sum(w * y) / np.sum(w)
    q = np.sum(w * (y - fixed) ** 2)
    df = len(y) - 1
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    wr = 1 / (v + tau2)
    random = np.sum(wr * y) / np.sum(wr)
    se = math.sqrt(1 / np.sum(wr))
    return {
        'fixed_effect': fixed,
        'fixed_se': math.sqrt(1 / np.sum(w)),
        'fixed_z': fixed / math.sqrt(1 / np.sum(w)),
        'q': q,
        'q_p': float(chi2.sf(q, df)) if df > 0 else np.nan,
        'i2_percent': max(0.0, 100 * (q - df) / q) if q > 0 else 0.0,
        'tau2': tau2,
        'random_effect': random,
        'random_se': se,
        'random_z': random / se,
    }


def main():
    diagnostics = run_diagnostics()
    calibrated = []
    for contrast in CONTRASTS:
        d = diagnostics[contrast]
        frame = pd.read_csv(TABLES / f'{contrast}_genes.csv.gz')
        k = frame['n_guides_used'].to_numpy(dtype=float)
        null_mean = np.sqrt(k) * d['control_stat_mean']
        frame['calibrated_z'] = (frame['stouffer_z'] - null_mean) / d['control_stat_sd']
        frame['study'] = frame['contrast'].map(STUDY_MAP)
        calibrated.append(frame)
    all_contrasts = pd.concat(calibrated, ignore_index=True)
    all_contrasts.to_csv(TABLES / 'controlled_contrasts_calibrated.tsv', sep='\t', index=False)

    # Collapse the five GSE178699 cell-line contrasts to one study-level score.
    within = all_contrasts.groupby(['study', 'gene'], sort=True).agg(
        n_contrasts=('calibrated_z', 'size'),
        study_z=('calibrated_z', lambda x: float(x.sum() / math.sqrt(len(x)))),
        median_log2fc=('median_log2fc', 'median'),
    ).reset_index()
    within = within[(within['study'] != 'GSE178699') | (within['n_contrasts'] >= 3)]
    within.to_csv(TABLES / 'study_level_scores.tsv', sep='\t', index=False)

    rows = []
    for gene, group in within.groupby('gene'):
        if len(group) < 3:
            continue
        y = group['study_z'].to_numpy(float)
        result = random_effects(y, np.ones(len(y)))
        rows.append({
            'gene': gene,
            'n_studies': len(group),
            'studies': ';'.join(group['study']),
            'study_z': ';'.join(f'{v:.6g}' for v in y),
            'median_study_log2fc': float(group['median_log2fc'].median()),
            **result,
            'fixed_p_two_sided': float(2 * norm.sf(abs(result['fixed_z']))),
            'fixed_p_positive': float(norm.sf(result['fixed_z'])),
            'random_p_two_sided': float(2 * norm.sf(abs(result['random_z']))),
            'random_p_positive': float(norm.sf(result['random_z'])),
        })
    meta = pd.DataFrame(rows)
    meta['fixed_q_positive'] = bh(meta['fixed_p_positive'])
    meta['random_q_positive'] = bh(meta['random_p_positive'])
    meta['random_q_two_sided'] = bh(meta['random_p_two_sided'])
    meta.to_csv(TABLES / 'study_meta_analysis.tsv', sep='\t', index=False)

    focus = meta[meta.gene.isin(['AAK1', 'ACE2', 'TMPRSS2', 'CTSL', 'AP2M1', 'CLTC', 'BMP2K', 'GAK'])].copy()
    focus.to_csv(TABLES / 'study_meta_focus.tsv', sep='\t', index=False)
    print(focus.to_string(index=False))

    # Contrast-level quality summary.
    quality = []
    for contrast in CONTRASTS:
        frame = all_contrasts[all_contrasts.contrast == contrast]
        quality.append({
            'contrast': contrast,
            'genes_tested': len(frame),
            'genes_q_positive_lt_0_05': int((frame.q_positive < 0.05).sum()),
            'aak1_q_positive': float(frame.loc[frame.gene == 'AAK1', 'q_positive'].iloc[0]),
            'ace2_rank': int(frame.loc[frame.gene == 'ACE2', 'rank_positive'].iloc[0]),
            'ace2_q_positive': float(frame.loc[frame.gene == 'ACE2', 'q_positive'].iloc[0]),
        })
    pd.DataFrame(quality).to_csv(TABLES / 'controlled_screen_quality.tsv', sep='\t', index=False)
    print(pd.DataFrame(quality).to_string(index=False))


if __name__ == '__main__':
    main()
