#!/usr/bin/env python3
"""Effect-size-only analysis for unreplicated or baseline-only CRISPR screens."""
from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path('/app/analysis')
OUT = ROOT / 'tables/crispr'
OUT.mkdir(parents=True, exist_ok=True)
FOCUS = ['AAK1', 'ACE2', 'TMPRSS2', 'CTSL', 'AP2M1', 'CLTC', 'BMP2K', 'GAK']


def median_ratio_factors(counts):
    values = counts.to_numpy(dtype=float)
    positive = (values > 0).all(axis=1)
    log_geo = np.mean(np.log(values[positive]), axis=1)
    ratios = values[positive] / np.exp(log_geo)[:, None]
    return pd.Series(np.median(ratios, axis=0), index=counts.columns), int(positive.sum())


def analyze(name, frame, id_col, gene_col, control_mask, contrasts, caveat):
    counts = frame.set_index(id_col)
    used_columns = []
    for numerator, denominator in contrasts:
        for column in numerator + denominator:
            if column not in used_columns:
                used_columns.append(column)
    factors, n_factor_guides = median_ratio_factors(counts[used_columns])
    normalized = counts[used_columns].div(factors, axis=1)
    genes = counts[gene_col].astype(str)
    controls = control_mask(genes)
    all_rows = []
    for numerator, denominator in contrasts:
        contrast_label = (
            f"{name}__{numerator[0]}_vs_{denominator[0]}"
        )
        num = normalized[numerator].mean(axis=1)
        den = normalized[denominator].mean(axis=1)
        lfc = np.log2((num + 1) / (den + 1))
        result = pd.DataFrame({'gene': genes, 'log2fc': lfc, 'is_control': controls})
        result = result[~result.is_control]
        gene = result.groupby('gene').agg(
            n_guides=('log2fc', 'size'),
            median_log2fc=('log2fc', 'median'),
            mean_log2fc=('log2fc', 'mean'),
            n_positive=('log2fc', lambda x: int((x > 0).sum())),
        )
        gene['rank_positive'] = gene['median_log2fc'].rank(method='min', ascending=False).astype(int)
        gene['percentile_positive'] = 100 * (len(gene) - gene['rank_positive'] + 1) / len(gene)
        gene.insert(0, 'contrast', contrast_label)
        gene.index.name = 'gene'
        all_rows.append(gene.reset_index())
    out = pd.concat(all_rows, ignore_index=True)
    out.to_csv(OUT / f'{name}_simple_genes.tsv', sep='\t', index=False)
    focus = out[out.gene.isin(FOCUS)]
    diagnostics = {
        'name': name,
        'caveat': caveat,
        'size_factors': factors.to_dict(),
        'n_guides_for_size_factors': n_factor_guides,
        'n_negative_control_guides': int(controls.sum()),
        'contrasts': [f'{a}_vs_{b}' for a, b in contrasts],
    }
    (OUT / f'{name}_simple_run.json').write_text(json.dumps(diagnostics, indent=2))
    return focus, diagnostics


def main():
    outputs = []
    diagnostics = []

    # GSE158298: GeCKOv2 guide counts, no replicates. The deposited guide IDs
    # carry their gene labels as a suffix, which is used directly.
    files = {
        'plasmid': 'GSM4796722_GeckoV2plasmid.counts.txt.gz',
        'preinfection': 'GSM4796723_PreInfection.counts.txt.gz',
        'MOI001': 'GSM4796724_SARS2MOI001.counts.txt.gz',
        'MOI03': 'GSM4796725_SARS2MOI03.counts.txt.gz',
    }
    frames = []
    for label, filename in files.items():
        f = pd.read_csv(ROOT / 'raw/geo/files/GSE158298' / filename, sep='\t', header=None, names=['raw_id', label])
        f['sgRNA'] = f['raw_id']
        frames.append(f[['sgRNA', label]])
    frame = frames[0]
    for f in frames[1:]:
        frame = frame.merge(f, on='sgRNA', how='outer')
    frame['Gene'] = frame['sgRNA'].str.extract(r'^HGLib[AB]_\d+_(.+)$')
    if frame.Gene.isna().any():
        raise RuntimeError(f"Unmapped GSE158298 guides: {frame.Gene.isna().sum()}")
    frame[list(files)] = frame[list(files)].fillna(0)
    focus, diag = analyze(
        'GSE158298_A549_ACE2', frame, 'sgRNA', 'Gene',
        lambda genes: genes.str.contains('Non-Targeting|NonTargeting|CTRL', regex=True, na=False),
        [(['MOI001'], ['preinfection']), (['MOI03'], ['preinfection'])],
        'One count library per condition; no replicate and no time-matched mock. Effect sizes only.',
    )
    outputs.append(focus); diagnostics.append(diag)

    # GSE237122: one unselected and one SARS-CoV-2 sample.
    frame = pd.read_csv(ROOT / 'raw/geo/files/GSE237122_IGROV1-Brunello-CRISPR.tsv.gz', sep='\t')
    focus, diag = analyze(
        'GSE237122_IGROV1', frame, 'sgRNA', 'Gene',
        lambda genes: genes.str.contains('Non-Targeting|CTRL', regex=True, na=False),
        [
            (['SARS-CoV-2'], ['Unselected IGROV-1 Brunello']),
            (['HCoV-OC43'], ['Unselected IGROV-1 Brunello']),
        ],
        'One sample per condition; unselected is not a time-matched mock. Effect sizes only.',
    )
    outputs.append(focus); diagnostics.append(diag)

    # GSE335103 HEK293T: one T0, one T6 uninfected, one infected sample.
    frame = pd.read_csv(ROOT / 'raw/geo/files/GSE335103_HEK293T_counts.txt.gz', sep='\t')
    focus, diag = analyze(
        'GSE335103_HEK293T', frame, 'sgRNA', 'Gene',
        lambda genes: genes.str.startswith('NonTargetingControlGuideForHuman_') | genes.eq('CTRL'),
        [(['Sample 2'], ['Sample 3'])],
        'One infected and one time-matched uninfected sample; no replicate. Effect sizes only.',
    )
    outputs.append(focus); diagnostics.append(diag)

    # GSE177537: replicated SARS conditions but only a day-0 baseline, so
    # infection and ordinary fitness are confounded.
    frame = pd.read_csv(ROOT / 'raw/geo/files/GSE177537_hek_ko_1_reads.tsv.gz', sep='\t')
    contrasts = [
        (['Cov-st-1', 'Cov-st-2', 'Cov-st-3', 'Cov-st-4'], ['T0puro1', 'T0puro2', 'T0puro3', 'T0puro4']),
        (['Cov-nd-0point1-1', 'Cov-nd-0point1-2', 'Cov-nd-0point1-3'], ['T0puro1', 'T0puro2', 'T0puro3', 'T0puro4']),
        (['Cov-nd-0point01-1', 'Cov-nd-0point01-2', 'Cov-nd-0point01-3'], ['T0puro1', 'T0puro2', 'T0puro3', 'T0puro4']),
        (['Cov-nd-ext-0point1-1', 'Cov-nd-ext-0point1-2', 'Cov-nd-ext-0point1-3'], ['T0puro1', 'T0puro2', 'T0puro3', 'T0puro4']),
        (['Cov-nd-ext-0point01-1', 'Cov-nd-ext-0point01-2', 'Cov-nd-ext-0point01-3'], ['T0puro1', 'T0puro2', 'T0puro3', 'T0puro4']),
    ]
    focus, diag = analyze(
        'GSE177537_HEK293_hACE2', frame, 'sgRNA', 'Gene',
        lambda genes: genes.str.contains('Non-Targeting|CTRL', regex=True, na=False),
        contrasts,
        'Replicated infection conditions, but the comparator is day 0 rather than a time-matched mock; fitness is confounded.',
    )
    outputs.append(focus); diagnostics.append(diag)

    result = pd.concat(outputs, ignore_index=True)
    result.to_csv(OUT / 'simple_screen_focus_genes.tsv', sep='\t', index=False)
    (OUT / 'simple_screen_diagnostics.json').write_text(json.dumps(diagnostics, indent=2))
    print(result.to_string(index=False))
    print(json.dumps(diagnostics, indent=2))


if __name__ == '__main__':
    main()
