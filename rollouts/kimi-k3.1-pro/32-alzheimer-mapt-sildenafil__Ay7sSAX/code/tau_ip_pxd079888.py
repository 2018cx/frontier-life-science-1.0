from pathlib import Path
import io, zipfile
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path('/app')
samples = pd.read_csv(ROOT / 'data/raw/PXD079888_community_annotated.sdrf.tsv', sep='\t')
samples['disease'] = samples['factor value[disease]']
samples['fraction'] = samples['source name'].str.extract(r'(PBS-soluble|sarkosyl-soluble) tau IP')[0].map({'PBS-soluble':'PBS','sarkosyl-soluble':'Sarkosyl'})
samples['ident'] = samples['assay name']
samples['person'] = samples['characteristics[individual]']
samples['run'] = samples['comment[technical replicate]'].astype(int)
with zipfile.ZipFile(ROOT / 'data/raw/PXD079888_Maxquant_output_Interactome.zip') as archive:
    groups = pd.read_csv(io.BytesIO(archive.read('txt/proteinGroups.txt')), sep='\t')
    with archive.open('txt/parameters.txt') as stream:
        print(stream.read().decode()[:2500])
print('SAMPLES')
print(samples[['ident','disease','fraction','person','run']].to_string(index=False))
print('MaxQuant protein rows',len(groups),'reverse flagged',groups['Reverse'].value_counts(dropna=False).to_dict())
lfq_cols = ['LFQ intensity ' + x for x in samples.ident]
intensity_cols = ['Intensity ' + x for x in samples.ident]
peptide_cols = ['Razor + unique peptides ' + x for x in samples.ident]
contaminants = groups['Potential contaminant'].eq('+')
reverse = groups['Reverse'].eq('+')
clean = groups[~contaminants & ~reverse]
print('n protein groups after Reverse/contaminant filter',len(clean))

# Add one to LFQ intensities for defined comparisons; display separate raw/zero rates.
longs = []
for col in lfq_cols:
    sample = col.removeprefix('LFQ intensity ')
    vals = clean[col].fillna(0)
    for protein_id, val in zip(clean['Protein IDs'], vals):
        if protein_id == 'P10636-8;P10636;P10636-9':
            pass
    data = samples[samples.ident.eq(sample)].iloc[0].to_dict()
    data.update({'protein_id':clean['Protein IDs'].tolist(),'value':np.log2(vals+1).tolist()})
    longs.append(pd.DataFrame(data))
long = pd.concat(longs,ignore_index=True)
long.to_csv(ROOT/'analysis/tables/PXD079888_LFQ_long.tsv.gz',sep='\t',index=False)

# Global median normalization, with bait-referenced sensitivity analysis.
values = long.pivot(index='protein_id',columns='ident',values='value').reindex(columns=samples.ident).T
median_centered = values.sub(values.median(axis=1),axis=0)
median_centered['MAPT_bait'] = median_centered['P10636-8;P10636;P10636-9']
median_centered = median_centered.drop(columns='MAPT_bait')
median_centered = median_centered.reset_index().merge(samples[['ident','disease','fraction','person','run']],on='ident')
median_centered.to_csv(ROOT/'analysis/tables/PXD079888_protein_normalized.tsv.gz',sep='\t',index=False)
bait = clean[clean['Gene names'].eq('MAPT')].copy()
print('Bait identifiers',bait[['Protein IDs','Gene names','Peptides','Sequence coverage [%]','Q-value','Reverse','Potential contaminant']].to_string(index=False))
print('Tau LFQ')
print(bait[['Protein IDs']+lfq_cols].to_string(index=False))

norm = values.sub(values['P10636-8;P10636;P10636-9'],axis=0)
norm = norm.reset_index().merge(samples[['ident','disease','fraction','person','run']],on='ident')
# Count raw supporting peptides at protein group level for tau.
for protein in ['P10636-8;P10636;P10636-9','P10636-5','P10636-6','P10636-7']:
 row = clean[clean['Protein IDs'].eq(protein)].iloc[0]
 print(protein,'median log2 razor+unique-peptides+1',
       np.log2(row[peptide_cols].astype(float)+1).median())
bait_support = clean[clean['Protein IDs'].eq('P10636-8;P10636;P10636-9')][peptide_cols].T.reset_index()
bait_support.columns = ['column','peptides']
bait_support['ident'] = bait_support.column.str.removeprefix('Razor + unique peptides ')
bait_support = bait_support.merge(samples,on='ident')
bait_support.to_csv(ROOT/'analysis/tables/PXD079888_MAPT_support.tsv',sep='\t',index=False)
for (d,f),sub in bait_support.groupby(['disease','fraction']):
 print('Tau peptide support',d,f,'median',sub.peptides.median(),'range',sub.peptides.min(),sub.peptides.max())

# Paired aggregation by person: fraction contrast within tau IP, not evidence of enrichment over IgG.
tau = norm[['ident','disease','fraction','person','run','P10636-8;P10636;P10636-9']].rename(columns={'P10636-8;P10636;P10636-9':'raw_bait'})
tau['remaining_proteins_median_log2'] = norm[sorted(set(norm.columns)-{'ident','disease','fraction','person','run','P10636-8;P10636;P10636-9'})].median(axis=1)
print(tau.to_string(index=False))
print('WARNING: no IgG/bait-minus controls, no healthy group: selected tau IP signal cannot estimate disease abundance.')
