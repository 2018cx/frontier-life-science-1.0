from pathlib import Path
import re
import tarfile
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

ROOT = Path('/app')
ARCHIVE = ROOT / 'data/raw/PXD047324_BA09_searches.tgz'
with tarfile.open(ARCHIVE) as archive:
    member = archive.getmember('Erika_BA09_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.55/proteins_table.txt')
    protein = pd.read_csv(archive.extractfile(member), sep='	', na_values='NA')
print('Protein table', protein.shape)
print(protein[protein['Gene Name'].eq('MAPT')].iloc[:, :8].to_string(index=False))
print(protein[protein['Description'].str.contains('Microtubule-associated protein tau', case=False, na=False)].shape)
with tarfile.open(ARCHIVE) as archive:
    name = 'Erika_BA09_searches_Uniprot202004_DeqMS_phospho_v2-3_20200929_11.55/ptm_peptidetable.txt'
    ptm = pd.read_csv(archive.extractfile(name), sep='	', na_values='NA')

print('PTM table', ptm.shape)
mapt = ptm[ptm['Protein(s)'].str.contains('P10636', na=False)].copy()
mapt.to_csv(ROOT / 'analysis/tables/PXD047324_MAPT_all_phosphopeptides.tsv', sep='	', index=False)
print('MAPT phosphopeptides', mapt.shape)
print(mapt.iloc[:, :14].to_string(index=False))
print('Channel number examples', mapt.columns[:60].tolist())
