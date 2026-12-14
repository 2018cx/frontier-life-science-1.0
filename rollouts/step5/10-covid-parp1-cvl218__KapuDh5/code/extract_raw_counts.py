import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse

from analysis.extract_expression import DATASETS, MODULES, SELECTED_GENES


def decode(value):
    return value.decode() if isinstance(value, bytes) else str(value)


def read_feature_names(group):
    feature = group['feature_name']
    if isinstance(feature, h5py.Dataset):
        return np.array([decode(value) for value in feature.asstr()[:]])
    categories = np.array([decode(value) for value in feature['categories'].asstr()[:]])
    codes = feature['codes'][:]
    return categories[codes]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def metadata_for_groups(obs, group_columns, group_codes, group_names):
    rows = []
    for code, name in enumerate(group_names):
        mask = group_codes == code
        row = {'group': name, 'n_cells': int(mask.sum())}
        for column in group_columns:
            values = obs.loc[mask, column].astype(object).fillna('NA').astype(str).unique().tolist()
            row[column] = values[0] if len(values) == 1 else json.dumps(values)
        for column in ['disease', 'age', 'sex', 'who_max', 'who_d0', 'who_d3', 'who_d7', 'who_d28', 'time_point', 'intubation_days', 'interval_death_symptoms_onset_days', 'pmi_h', 'total viral UMIs', 'viral takeover']:
            if column in obs.columns:
                values = obs.loc[mask, column]
                numeric = pd.to_numeric(values, errors='coerce')
                row[column] = float(numeric.mean()) if numeric.notna().any() else '|'.join(sorted(values.astype(object).fillna('NA').astype(str).unique()))
        rows.append(row)
    return pd.DataFrame(rows)


def extract(name, spec):
    path = Path(spec['path'])
    out = Path('analysis/intermediate') / name
    out.mkdir(parents=True, exist_ok=True)
    print(f'Reading metadata {name}', flush=True)
    adata = ad.read_h5ad(path, backed='r')
    obs = adata.obs.copy()
    obs['cell_index'] = np.arange(adata.n_obs)
    adata.file.close()
    with h5py.File(path, 'r') as handle:
        raw = handle['raw/X']
        data = raw['data']
        indices = raw['indices']
        indptr = raw['indptr']
        n_cells = len(indptr) - 1
        symbols = read_feature_names(handle['raw/var'])
        ensembl_ids = np.array([decode(value) for value in handle['raw/var/_index'].asstr()[:]])
        symbol_to_index = {}
        for index, symbol in enumerate(symbols):
            symbol_to_index.setdefault(symbol, index)
        selected = [symbol_to_index[gene] for gene in SELECTED_GENES if gene in symbol_to_index]
        selected_symbols = [symbols[index] for index in selected]
        group_values = obs[spec['group_columns']].astype(object).fillna('NA').astype(str).agg('|'.join, axis=1)
        group_codes, group_names = pd.factorize(group_values, sort=True)
        group_counts = np.zeros((len(group_names), len(symbols)), dtype=np.float64)
        selected_counts = np.zeros((n_cells, len(selected)), dtype=np.float32)
        library_sizes = np.zeros(n_cells, dtype=np.float64)
        chunk_size = 2048
        for start in range(0, n_cells, chunk_size):
            stop = min(start + chunk_size, n_cells)
            first = int(indptr[start])
            last = int(indptr[stop])
            chunk = sparse.csr_matrix(
                (data[first:last], indices[first:last], indptr[start:stop + 1] - first),
                shape=(stop - start, len(symbols)),
            )
            chunk = chunk.astype(np.float32)
            library_sizes[start:stop] = np.asarray(chunk.sum(axis=1)).ravel()
            selected_counts[start:stop, :] = chunk[:, selected].toarray()
            codes = group_codes[start:stop]
            for code in np.unique(codes):
                group_counts[code] += np.asarray(chunk[codes == code].sum(axis=0)).ravel()
            if start % (chunk_size * 10) == 0:
                print(name, 'rows', start, stop, flush=True)
    selected_logcpm = np.log1p(selected_counts / library_sizes[:, None] * 1_000_000.0)
    totals = group_counts.sum(axis=1)
    cpm = group_counts / totals[:, None] * 1_000_000.0
    logcpm = np.log1p(cpm)
    metadata = metadata_for_groups(obs, spec['group_columns'], group_codes, group_names)
    np.savez_compressed(out / 'selected_cell_log_expression.npz', expression=selected_logcpm.astype(np.float32), genes=np.array(selected_symbols), cell_index=obs['cell_index'].to_numpy())
    obs.to_csv(out / 'cell_metadata.csv.gz', index=False, compression='gzip')
    np.save(out / 'pseudobulk_counts.npy', group_counts.astype(np.float32))
    np.save(out / 'pseudobulk_cpm.npy', cpm.astype(np.float32))
    np.save(out / 'pseudobulk_logcpm.npy', logcpm.astype(np.float32))
    np.save(out / 'gene_symbols.npy', symbols)
    np.save(out / 'ensembl_ids.npy', ensembl_ids)
    metadata.to_csv(out / 'pseudobulk_metadata.csv', index=False)
    summary = {
        'dataset': name,
        'dataset_id': spec['dataset_id'],
        'dataset_version_id': spec['dataset_version_id'],
        'source_path': str(path),
        'sha256': sha256(path),
        'n_cells': int(n_cells),
        'n_genes': int(len(symbols)),
        'matrix_transform': 'raw sparse UMI counts; library-size CPM then log1p for expression summaries',
        'raw_library_size_quantiles': np.quantile(library_sizes, [0, 0.25, 0.5, 0.75, 1]).tolist(),
        'group_columns': spec['group_columns'],
        'n_pseudobulk_groups': int(len(group_names)),
        'selected_genes_found': selected_symbols,
        'selected_genes_missing': sorted(set(SELECTED_GENES) - set(selected_symbols)),
        'modules': MODULES,
    }
    (out / 'extraction_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps({key: summary[key] for key in ['n_cells', 'n_genes', 'n_pseudobulk_groups', 'raw_library_size_quantiles', 'selected_genes_missing']}, indent=2), flush=True)


if __name__ == '__main__':
    import sys
    names = sys.argv[1:] or list(DATASETS)
    for dataset_name in names:
        extract(dataset_name, DATASETS[dataset_name])
