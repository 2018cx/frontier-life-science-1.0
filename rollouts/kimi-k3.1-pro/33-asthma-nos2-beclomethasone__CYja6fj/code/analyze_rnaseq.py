import pathlib
import re
import gzip
import glob
import pandas as pd
import numpy as np
from scipy import stats
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

ROOT = pathlib.Path('/app')
OUT = ROOT / 'analysis'
DATA = ROOT / 'data'


def make_counts(folder):
    series = []
    for filename in sorted(glob.glob(str(folder / '*count.txt.gz'))) + sorted(glob.glob(str(folder / '*out.txt.gz'))):
        gsm = pathlib.Path(filename).name.split('_')[0]
        d = pd.read_csv(filename, sep='\t', names=['gene', gsm], index_col=0)
        series.append(d)
    x = pd.concat(series, axis=1).T
    assert x.index.is_unique and not x.isna().any().any()
    return x


def geo_metadata(gsms):
    rows = []
    for gsm in gsms:
        lines = (DATA / 'metadata' / f'{gsm}.txt').read_text().splitlines()
        row = {'gsm': gsm}
        for line in lines:
            if line.startswith('!Sample_title = '):
                row['title'] = line.split(' = ', 1)[1]
            if line.startswith('!Sample_characteristics_ch1 = '):
                text = line.split(' = ', 1)[1]
                key, value = text.split(':', 1)
                row[key.strip().lower().replace(' ', '_')] = value.strip()
            if line.startswith('!Sample_description = '):
                row['description'] = line.split(' = ', 1)[1]
        rows.append(row)
    return pd.DataFrame(rows).set_index('gsm')


def clean_gene_names(ids):
    return [x.split('.')[0] for x in ids]


def fit_deseq(counts, metadata, design, group_column, numerator, denominator, label, genes):
    keep = metadata[group_column].isin([numerator, denominator])
    meta = metadata.loc[keep].copy()
    meta[group_column] = pd.Categorical(meta[group_column], categories=[denominator, numerator])
    cts = counts.loc[keep]
    cts = cts.loc[:, clean_gene_names(cts.columns)]
    print('\nANALYSIS', label, 'deseq_version', __import__('pydeseq2').__version__)
    print('design', design, 'contrast', group_column, numerator, 'vs', denominator)
    print(meta[group_column].value_counts().to_string())
    print('NOS2 raw counts', cts['ENSG00000007171'].to_dict())
    print('library sizes', cts.sum(axis=1).to_dict())
    # Keep all genes for DESeq's dispersion and normalization estimation; the
    # independent-filter step at significance only drops uninformative genes.
    dds = DeseqDataSet(counts=cts, metadata=meta, design=design, refit_cooks=True, quiet=False)
    dds.deseq2()
    print('design columns', dds.obsm['design_matrix'].columns.tolist())
    print('condition levels', dds.obs[group_column].unique().tolist())
    stat_res = DeseqStats(dds, contrast=[group_column, numerator, denominator], alpha=0.05, independent_filter=False, quiet=False)
    stat_res.summary()
    res = stat_res.results_df
    size = pd.Series(dds.obs['size_factors'], index=cts.index)
    normalized = cts.div(size, axis=0)
    print('size factors', size.to_dict())
    for gene, symbol in genes.items():
        r = res.loc[gene]
        print(label, symbol, gene, 'baseMean', r['baseMean'], 'log2FC', r['log2FoldChange'], 'lfcSE', r['lfcSE'], 'stat', r['stat'], 'pvalue', r['pvalue'])
        print('normalized counts', normalized[gene].to_dict())
    res.to_csv(OUT / f'{label}_deseq.csv')
    (cts).to_csv(OUT / f'{label}_counts.csv')
    normalized.to_csv(OUT / f'{label}_normalized_counts.csv')


def severity():
    counts = make_counts(DATA / 'GSE161245')
    meta = geo_metadata(counts.index)
    print('\nGSE161245 metadata')
    print(meta[['title', 'description', 'donor']].to_string())
    genes = {'ENSG00000007171': 'NOS2', 'ENSG00000169245': 'CXCL9', 'ENSG00000169245': 'CXCL10'}
    fit_deseq(counts, meta, '~donor', 'donor', 'Severe asthma patients', 'Healthy controls', 'GSE161245_severe_vs_control', genes)


def inhibition():
    counts = make_counts(DATA / 'GSE280802')
    meta = geo_metadata(counts.index)
    print('\nGSE280802 metadata')
    print(meta.to_string())
    genes = {'ENSG00000007171': 'NOS2', 'ENSG00000164867': 'NOS3', 'ENSG00000169245': 'CXCL9', 'ENSG00000169245': 'CXCL10'}
    cts = counts.copy()
    cts.columns = clean_gene_names(cts.columns)
    size = cts.div(cts.sum(axis=1), axis=0) * 1e6
    print('NOS2 CPM', size['ENSG00000007171'].to_dict())
    print('library sizes', cts.sum(axis=1).to_dict())
    size.to_csv(OUT / 'GSE280802_cpm.csv')
    fit_deseq(counts, meta, '~treatment', 'treatment', 'cytokines', 'untreated', 'GSE280802_cytokine_vs_untreated', genes)
    fit_deseq(counts, meta, '~treatment', 'treatment', 'cytokine+1400W', 'cytokines', 'GSE280802_cytokine1400W_vs_cytokine', genes)
    fit_deseq(counts, meta, '~treatment', 'treatment', '1400W only', 'untreated', 'GSE280802_1400W_vs_untreated', genes)


if __name__ == '__main__':
    import sys
    if 'severity' in sys.argv: severity()
    if 'inhibition' in sys.argv: inhibition()
