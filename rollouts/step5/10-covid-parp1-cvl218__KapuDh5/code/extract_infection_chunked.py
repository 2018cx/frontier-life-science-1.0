import hashlib
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from analysis.extract_expression import MODULES, SELECTED_GENES


path = Path('data/infection1_lung.h5ad')
out = Path('analysis/intermediate/infection_lung')
out.mkdir(parents=True, exist_ok=True)
adata = ad.read_h5ad(path, backed='r')
obs = adata.obs.copy()
obs['cell_index'] = np.arange(adata.n_obs)
symbols = adata.var['feature_name'].astype(str).to_numpy()
ensembl_ids = adata.var_names.astype(str).to_numpy()
adata.file.close()
symbol_to_index = {}
for index, symbol in enumerate(symbols):
    symbol_to_index.setdefault(symbol, index)
selected = [symbol_to_index[gene] for gene in SELECTED_GENES if gene in symbol_to_index]
selected_symbols = [symbols[index] for index in selected]
group_values = obs[['virus_strain', 'cell_type']].astype(object).fillna('NA').astype(str).agg('|'.join, axis=1)
group_codes, group_names = pd.factorize(group_values, sort=True)
group_sums = np.zeros((len(group_names), len(symbols)), dtype=np.float64)
selected_log = np.zeros((len(obs), len(selected)), dtype=np.float32)
library_sizes = np.zeros(len(obs), dtype=np.float64)
chunk_size = 512
with h5py.File(path, 'r') as handle:
    matrix = handle['X']
    print('matrix', matrix.shape, matrix.dtype, matrix.chunks, matrix.compression, flush=True)
    for start in range(0, matrix.shape[0], chunk_size):
        stop = min(start + chunk_size, matrix.shape[0])
        block = matrix[start:stop, :]
        selected_log[start:stop, :] = block[:, selected]
        linear = np.expm1(block).astype(np.float32)
        library_sizes[start:stop] = linear.sum(axis=1)
        codes = group_codes[start:stop]
        for code in np.unique(codes):
            group_sums[code] += linear[codes == code].sum(axis=0, dtype=np.float64)
        if start % (chunk_size * 10) == 0:
            print('rows', start, stop, flush=True)
totals = group_sums.sum(axis=1)
cpm = group_sums / totals[:, None] * 1_000_000.0
logcpm = np.log1p(cpm)
metadata_rows = []
for code, name in enumerate(group_names):
    mask = group_codes == code
    row = {'group': name, 'n_cells': int(mask.sum())}
    for column in ['virus_strain', 'cell_type']:
        values = obs.loc[mask, column].astype(object).fillna('NA').astype(str).unique().tolist()
        row[column] = values[0] if len(values) == 1 else json.dumps(values)
    for column in ['disease', 'age', 'sex', 'time_point', 'total viral UMIs', 'viral takeover']:
        if column in obs.columns:
            values = obs.loc[mask, column]
            numeric = pd.to_numeric(values, errors='coerce')
            row[column] = float(numeric.mean()) if numeric.notna().any() else '|'.join(sorted(values.astype(object).fillna('NA').astype(str).unique()))
    metadata_rows.append(row)
np.savez_compressed(out / 'selected_cell_log_expression.npz', expression=selected_log, genes=np.array(selected_symbols), cell_index=obs['cell_index'].to_numpy())
obs.to_csv(out / 'cell_metadata.csv.gz', index=False, compression='gzip')
np.save(out / 'pseudobulk_logcpm.npy', logcpm.astype(np.float32))
np.save(out / 'pseudobulk_cpm.npy', cpm.astype(np.float32))
np.save(out / 'gene_symbols.npy', symbols)
np.save(out / 'ensembl_ids.npy', ensembl_ids)
pd.DataFrame(metadata_rows).to_csv(out / 'pseudobulk_metadata.csv', index=False)
digest = hashlib.sha256()
with open(path, 'rb') as handle:
    for block in iter(lambda: handle.read(1024 * 1024), b''):
        digest.update(block)
summary = {
    'dataset': 'infection_lung',
    'dataset_id': '2ac76f1b-43ef-4271-8686-2f165570989f',
    'dataset_version_id': '0f476931-bff3-49fc-868f-8885e0a163a6',
    'source_path': str(path),
    'sha256': digest.hexdigest(),
    'n_cells': int(len(obs)),
    'n_genes': int(len(symbols)),
    'matrix_transform': 'log1p(normalized expression); expm1 used before aggregation',
    'reconstructed_library_size_quantiles': np.quantile(library_sizes, [0, 0.25, 0.5, 0.75, 1]).tolist(),
    'group_columns': ['virus_strain', 'cell_type'],
    'n_pseudobulk_groups': int(len(group_names)),
    'selected_genes_found': selected_symbols,
    'selected_genes_missing': sorted(set(SELECTED_GENES) - set(selected_symbols)),
    'modules': MODULES,
}
(out / 'extraction_summary.json').write_text(json.dumps(summary, indent=2))
print(json.dumps({key: summary[key] for key in ['n_cells', 'n_genes', 'n_pseudobulk_groups', 'reconstructed_library_size_quantiles', 'selected_genes_missing']}, indent=2), flush=True)
