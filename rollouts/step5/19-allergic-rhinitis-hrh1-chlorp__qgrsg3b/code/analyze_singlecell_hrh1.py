import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


out = Path('/app/analysis')
h5_path = out / 'objects__GSE261706_annotated_slim.h5ad'
genes = [
    'HRH1', 'HDC', 'HRH2', 'HRH3', 'HRH4',
    'PECAM1', 'VWF', 'KDR', 'CDH5', 'PLVAP', 'EMCN',
    'EPCAM', 'KRT8', 'KRT18', 'COL1A1', 'DCN', 'PTPRC',
    'LST1', 'FCN1', 'MS4A1', 'CD3D', 'CD3E', 'GNLY', 'NKG7',
    'KIT', 'TPSAB2', 'SCN10A', 'SCN11A', 'NTRK1', 'P2RX3',
    'SNAP25', 'TRPV1', 'PRPH', 'CALCA', 'NEFH', 'TUBB3',
]

with h5py.File(h5_path, 'r') as f:
    var_names = np.asarray(f['var/_index']).astype(str)
    n_genes = len(var_names)
    gene_to_index = {gene: index for index, gene in enumerate(var_names)}
    present_genes = [gene for gene in genes if gene in gene_to_index]
    gene_indices = np.asarray([gene_to_index[gene] for gene in present_genes], dtype=np.int32)

    def categorical(name):
        group = f[f'obs/{name}']
        categories = np.asarray(group['categories']).astype(str)
        codes = np.asarray(group['codes'])
        return categories[codes]

    celltype = categorical('celltype')
    donor = categorical('donor')
    group = categorical('group')
    total_counts = np.asarray(f['obs/total_counts']).astype(float)
    n_genes_by_counts = np.asarray(f['obs/n_genes_by_counts']).astype(int)

    counts_group = f['layers/counts']
    x_group = f['X']
    indptr = np.asarray(counts_group['indptr'], dtype=np.int64)
    n_cells = len(celltype)
    values = np.zeros((n_cells, len(present_genes)), dtype=np.float32)
    hrh1_x = np.zeros(n_cells, dtype=np.float32)
    chunk_size = 4000
    for start in range(0, n_cells, chunk_size):
        end = min(start + chunk_size, n_cells)
        data = np.asarray(counts_group['data'][indptr[start]:indptr[end]], dtype=np.float32)
        indices = np.asarray(counts_group['indices'][indptr[start]:indptr[end]], dtype=np.int32)
        local_indptr = indptr[start:end + 1] - indptr[start]
        matrix = sparse.csr_matrix((data, indices, local_indptr), shape=(end - start, n_genes))
        values[start:end] = matrix[:, gene_indices].toarray()
        hrh1_index = gene_to_index['HRH1']
        hrh1_x[start:end] = np.asarray(x_group['data'][indptr[start]:indptr[end]], dtype=np.float32)[
            np.asarray(x_group['indices'][indptr[start]:indptr[end]], dtype=np.int32) == hrh1_index
        ].sum() if False else 0

    hrh1_index = gene_to_index['HRH1']
    x_indptr = np.asarray(x_group['indptr'], dtype=np.int64)
    for start in range(0, n_cells, chunk_size):
        end = min(start + chunk_size, n_cells)
        data = np.asarray(x_group['data'][x_indptr[start]:x_indptr[end]], dtype=np.float32)
        indices = np.asarray(x_group['indices'][x_indptr[start]:x_indptr[end]], dtype=np.int32)
        local_indptr = x_indptr[start:end + 1] - x_indptr[start]
        matrix = sparse.csr_matrix((data, indices, local_indptr), shape=(end - start, n_genes))
        hrh1_x[start:end] = matrix[:, hrh1_index].toarray().ravel()

counts = pd.DataFrame(values, columns=present_genes)
counts['celltype'] = celltype
counts['donor'] = donor
counts['group'] = group
counts['total_counts'] = total_counts
counts['n_genes_by_counts'] = n_genes_by_counts

summary_rows = []
for cell_type in sorted(counts.celltype.unique()):
    subset = counts[counts.celltype == cell_type]
    for gene in present_genes:
        vector = subset[gene].to_numpy()
        cpm = vector / subset['total_counts'].to_numpy() * 1e6
        summary_rows.append({
            'celltype': cell_type,
            'gene': gene,
            'cells': len(subset),
            'cells_detected': int((vector > 0).sum()),
            'detection_fraction': float((vector > 0).mean()),
            'raw_total': float(vector.sum()),
            'raw_median': float(np.median(vector)),
            'raw_max': float(vector.max()),
            'cpm_mean': float(cpm.mean()),
            'cpm_median': float(np.median(cpm)),
        })
summary = pd.DataFrame(summary_rows)
summary.to_csv(out / 'gse261706_singlecell_gene_celltype_summary.csv', index=False)

focus_rows = []
for (cell_type, donor_id, disease_group), subset in counts.groupby(['celltype', 'donor', 'group'], sort=True):
    row = {
        'celltype': cell_type,
        'donor': donor_id,
        'group': disease_group,
        'cells': len(subset),
    }
    for gene in ['HRH1', 'HDC', 'PECAM1', 'VWF', 'PLVAP', 'EPCAM', 'KRT8']:
        if gene in subset:
            row[f'{gene}_total'] = float(subset[gene].sum())
            row[f'{gene}_detected'] = int((subset[gene] > 0).sum())
    focus_rows.append(row)
focus = pd.DataFrame(focus_rows)
focus.to_csv(out / 'gse261706_singlecell_donor_celltype_focus.csv', index=False)

endothelial = counts[counts.celltype == 'Endothelial'].copy()
endothelial['HRH1_detected'] = endothelial['HRH1'] > 0
endothelial['any_endothelial_marker'] = endothelial[['PECAM1', 'VWF', 'PLVAP']].gt(0).any(axis=1)
endothelial['epithelial_marker_EPCAM_or_KRT8'] = endothelial[['EPCAM', 'KRT8']].gt(0).any(axis=1)
endothelial['both_epithelial_markers'] = endothelial[['EPCAM', 'KRT8']].gt(0).all(axis=1)
endothelial['HRH1_cpm'] = endothelial['HRH1'] / endothelial['total_counts'] * 1e6
endothelial.to_csv(out / 'gse261706_endothelial_cells_hrh1.csv', index=False)

endothelial_comparison = {}
for detected in [False, True]:
    subset = endothelial[endothelial.HRH1_detected == detected]
    endothelial_comparison['HRH1_positive' if detected else 'HRH1_negative'] = {
        'cells': int(len(subset)),
        'median_total_counts': float(subset.total_counts.median()),
        'median_n_genes': float(subset.n_genes_by_counts.median()),
        'EPCAM_or_KRT8_positive_fraction': float(subset.epithelial_marker_EPCAM_or_KRT8.mean()),
        'both_EPCAM_and_KRT8_positive_fraction': float(subset.both_epithelial_markers.mean()),
        'any_endothelial_marker_positive_fraction': float(subset.any_endothelial_marker.mean()),
    }

neuronal_genes = ['SCN10A', 'SCN11A', 'NTRK1', 'P2RX3', 'SNAP25', 'TRPV1', 'PRPH', 'CALCA', 'NEFH', 'TUBB3']
neuronal = summary[summary.gene.isin(neuronal_genes)].copy()
neuronal.to_csv(out / 'gse261706_neuronal_marker_summary.csv', index=False)

pseudobulk = pd.read_csv(out / 'GSE261706_pseudobulk2_counts.csv', index_col=0)
pseudobulk_units = pd.read_csv(out / 'GSE261706_pseudobulk2_units.csv').set_index('unit').loc[pseudobulk.columns]
reconciliation_rows = []
for gene in ['HRH1', 'HDC', 'PECAM1', 'VWF', 'PLVAP', 'EPCAM', 'KRT8']:
    for unit in pseudobulk.columns:
        cell_type = pseudobulk_units.loc[unit, 'celltype']
        donor_id = pseudobulk_units.loc[unit, 'donor']
        single_total = float(counts[(counts.celltype == cell_type) & (counts.donor == donor_id)][gene].sum())
        bulk_total = float(pseudobulk.loc[gene, unit])
        reconciliation_rows.append({
            'gene': gene,
            'unit': unit,
            'singlecell_sum': single_total,
            'pseudobulk_count': bulk_total,
            'difference': single_total - bulk_total,
        })
reconciliation = pd.DataFrame(reconciliation_rows)
reconciliation.to_csv(out / 'gse261706_pseudobulk_reconciliation.csv', index=False)

result = {
    'shape': [int(n_cells), int(n_genes)],
    'counts_layer_used': 'layers/counts',
    'X_equals_counts_for_HRH1': bool(np.array_equal(hrh1_x, counts['HRH1'].to_numpy())),
    'HRH1_X_vs_counts_max_abs_difference': float(np.max(np.abs(hrh1_x - counts['HRH1'].to_numpy()))),
    'pseudobulk_reconciliation_max_abs_difference': float(reconciliation.difference.abs().max()),
    'endothelial': {
        'cells': int(len(endothelial)),
        'HRH1_detected_cells': int(endothelial.HRH1_detected.sum()),
        'HRH1_detection_fraction': float(endothelial.HRH1_detected.mean()),
        'HRH1_total_counts': float(endothelial.HRH1.sum()),
        'HRH1_max_count': float(endothelial.HRH1.max()),
        'HRH1_mean_CPM': float(endothelial.HRH1_cpm.mean()),
        'comparison': endothelial_comparison,
    },
    'celltypes_present': sorted(counts.celltype.unique().tolist()),
    'neuronal_marker_genes': neuronal_genes,
}
(out / 'gse261706_singlecell_hrh1_summary.json').write_text(json.dumps(result, indent=2) + '\n')

print(json.dumps(result, indent=2))
print('\nHRH1 BY CELLTYPE')
print(summary[summary.gene == 'HRH1'].sort_values('cpm_mean', ascending=False).to_string(index=False))
print('\nHDC BY CELLTYPE')
print(summary[summary.gene == 'HDC'].sort_values('cpm_mean', ascending=False).head(10).to_string(index=False))
print('\nNEURONAL MARKERS: TOP CELLTYPE PER GENE')
for gene in neuronal_genes:
    subset = summary[summary.gene == gene].sort_values('cpm_mean', ascending=False).head(3)
    print('\n' + gene)
    print(subset[['celltype', 'cells_detected', 'detection_fraction', 'raw_total', 'cpm_mean']].to_string(index=False))
