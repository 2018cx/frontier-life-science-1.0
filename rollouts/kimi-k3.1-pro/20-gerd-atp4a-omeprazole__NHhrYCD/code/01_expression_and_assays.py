import csv, gzip, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parent.parent
RAW = ROOT / 'analysis/raw'
TABLES = ROOT / 'analysis/tables'
TABLES.mkdir(parents=True, exist_ok=True)
genes = ['ATP4A','ATP4B','KCNE2','ATP12A','ATP1A1','ATP2C2','ATP6V1B1','SLC4A2','HRH2','HRH1','HRH3','HRH4','CCKBR','CHRM3','CHRM1','HDC','CHGA','CHGB','CLDN18','PGA5','PGC','MUC5AC','MUC6','GAST','LIPF']
with zipfile.ZipFile(RAW / 'hpa_consensus.zip') as archive:
    with archive.open('rna_tissue_consensus.tsv') as stream:
        use = pd.read_csv(stream, sep='\t', usecols=['Gene','Gene name','Tissue','nTPM'])
selected = use[use['Gene name'].isin(genes)].copy()
selected['next_highest_nTPM'] = np.nan
selected['next_highest_tissue'] = ''
selected['stomach_over_max_other'] = np.nan
selected['stomach_over_median_other'] = np.nan
for gene in genes:
    v = selected[selected['Gene name'].eq(gene)]
    if v.empty: continue
    stomach = v[v.Tissue.eq('stomach')]
    others = v[v.Tissue.ne('stomach')].sort_values('nTPM', ascending=False)
    if stomach.empty: continue
    selected.loc[stomach.index, 'next_highest_nTPM'] = others.nTPM.iloc[0]
    selected.loc[stomach.index, 'next_highest_tissue'] = others.Tissue.iloc[0]
    selected.loc[stomach.index, 'stomach_over_max_other'] = stomach.nTPM.iloc[0] / max(others.nTPM.iloc[0], 0.1)
    selected.loc[stomach.index, 'stomach_over_median_other'] = stomach.nTPM.iloc[0] / max(others.nTPM.median(), 0.1)
selected.to_csv(TABLES/'tissue_expression.tsv', sep='\t', index=False)
print('BULK: Human Protein Atlas consensus downloaded', len(use), 'rows;', use.Tissue.nunique(), 'tissues')
print(selected[selected.Tissue.eq('stomach')][['Gene name','Tissue','nTPM','next_highest_nTPM','next_highest_tissue','stomach_over_max_other']].to_string(index=False))

platform_path = ROOT / 'data/geo/GSE3240/platform.txt'
lines = platform_path.read_text(encoding='latin1').splitlines()
start = lines.index('!platform_table_begin') + 1
end = lines.index('!platform_table_end')
platform = pd.read_csv(lines[start:end] and __import__('io').StringIO('\n'.join(lines[start:end])), sep='\t', dtype=str)
samples = []
with gzip.open(ROOT / 'data/geo/GSE3240/series_matrix.txt.gz', 'rt', encoding='latin1') as stream:
    in_table = False
    for line in stream:
        if line.startswith('!Sample_geo_accession'):
            ids = next(csv.reader([line], delimiter='\t'))[1:]
        if line.startswith('!Sample_title'):
            titles = next(csv.reader([line], delimiter='\t'))[1:]
        if line.startswith('!series_matrix_table_begin'):
            in_table = True; continue
        if line.startswith('!series_matrix_table_end'): break
        if in_table: samples.append(line)
values = pd.read_csv(__import__('io').StringIO(''.join(samples)), sep='\t', na_values=[''])
values.columns = [column.strip(chr(34)) for column in values.columns]
values = values.rename(columns={'ID_REF':'ID'})
values['ID'] = values.ID.astype(str)
platform['ID'] = platform.ID.astype(int).astype(str)
annotated = platform.merge(values, on='ID', how='inner')
gene_long = annotated.melt(id_vars=platform.columns.tolist(), var_name='sample', value_name='log2_treated_pre')
gene_long['patient'] = gene_long['sample'].map(dict(zip(ids, [x.rsplit(' ',1)[-1] for x in titles])))
gene_long['log2_treated_pre'] = pd.to_numeric(gene_long.log2_treated_pre, errors='coerce')
rows=[]
for gene, frame in gene_long.groupby('Gene symbol', dropna=False):
    x = frame.log2_treated_pre.dropna()
    if gene in genes and len(x):
        mean=x.mean(); test=stats.ttest_1samp(x,0)
        interval=stats.t.interval(.95,len(x)-1,loc=mean,scale=stats.sem(x)) if len(x)>1 else [np.nan,np.nan]
        rows.append({'gene':gene,'n_patients':len(x),'n_raw_intensities_nonmissing':len(x),'mean_log2_treated_pre':mean,'geometric_mean_fold':2**mean,'CI95_low':interval[0],'CI95_high':interval[1],'t':test.statistic,'p':test.pvalue})
result=pd.DataFrame(rows).sort_values('p')
print('\nGERD paired arrays: 40 mg daily, final week of 90 days; Cy5 treated / Cy3 same-person pretreatment')
print(result.to_string(index=False))
gene_long.to_csv(TABLES/'GSE3240_mapped_long.tsv',sep='\t',index=False)
result.to_csv(TABLES/'GSE3240_expression_stats.tsv',sep='\t',index=False)
annotated.to_csv(TABLES/'GSE3240_annotated_values.tsv',sep='\t',index=False)
print('platform',len(platform),'nonmissing samples',len(ids),'genes table',annotated['Gene symbol'].nunique())
