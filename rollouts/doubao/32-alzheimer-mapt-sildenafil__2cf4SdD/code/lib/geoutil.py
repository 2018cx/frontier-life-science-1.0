import gzip, io, re
import pandas as pd
import numpy as np

def read_series_matrix(path):
    """Parse a GEO series matrix .txt.gz into (expression DataFrame [probes x GSM], metadata DataFrame)."""
    op = gzip.open if path.endswith('.gz') else open
    meta_rows = {}
    table_lines = []
    in_table = False
    with op(path, 'rt', encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('!series_matrix_table_begin'):
                in_table = True
                continue
            if line.startswith('!series_matrix_table_end'):
                break
            if in_table:
                table_lines.append(line)
            elif line.startswith('!Sample_') or line.startswith('!series_'):
                key, _, val = line.partition('\t')
                vals = [v.strip('"') for v in val.split('\t')]
                meta_rows.setdefault(key, []).append(vals)
    # expression table
    tbl = pd.read_csv(io.StringIO('\n'.join(table_lines)), sep='\t', index_col=0, low_memory=False)
    tbl = tbl.dropna(how='all')
    # sample metadata: collapse repeated keys
    smeta = {}
    samples = list(tbl.columns)
    for key, list_of_vals in meta_rows.items():
        if not key.startswith('!Sample_'):
            continue
        for vals in list_of_vals:
            if len(vals) == len(samples):
                if key not in smeta:
                    smeta[key] = vals
                else:
                    smeta[key] = [f'{a} || {b}' for a, b in zip(smeta[key], vals)]
    meta = pd.DataFrame(smeta, index=samples)
    return tbl, meta

def characteristics_dict(meta):
    """Explode !Sample_characteristics_ch1 columns into factor columns."""
    out = pd.DataFrame(index=meta.index)
    cols = [c for c in meta.columns if c.startswith('!Sample_characteristics_ch1')]
    for c in cols:
        for gsm, val in meta[c].items():
            for piece in str(val).split(' || '):
                if ':' in piece:
                    k, v = piece.split(':', 1)
                    k, v = k.strip(), v.strip()
                    out.loc[gsm, k] = v
    for c in ('!Sample_title', '!Sample_source_name_ch1', '!Sample_geo_accession'):
        if c in meta.columns:
            out[c.replace('!Sample_', '')] = meta[c].values
    return out

def log2_if_needed(expr):
    """Microarray values >50 assumed linear; log2 transform."""
    med = np.nanmedian(expr.values.astype(float))
    if med > 50:
        return np.log2(expr.astype(float) + 1)
    return expr.astype(float)
