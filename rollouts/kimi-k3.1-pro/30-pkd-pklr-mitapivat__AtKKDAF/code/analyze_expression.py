#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,gzip,re
root=Path('/app')
counts=pd.read_csv(root/'data/raw/geo/GSE289025_raw_count.csv.gz',index_col=0)
with gzip.open(root/'data/raw/geo/GSE289025_series_matrix.txt.gz','rt') as f:lines=list(f)
def vals(prefix):
 return [x.strip('" ') for x in next(x for x in lines if x.startswith(prefix)).rstrip('\r\n').split('\t')[1:]]
titles=vals('!Sample_title');accessions=vals('!Sample_geo_accession')
for title,accession,count_col in zip(titles,accessions,counts):
 print('METADATA',title,accession,count_col)
# Metadata and count column order agree; RBC7 samples are explicitly early, the other six late.
stage={c:('early' if c.startswith('RBC7_') else 'late') for c in counts}
libsize=counts.sum(axis=0);cpm=counts.div(libsize,axis=1)*1e6
selected=[g for g in ['PKLR','PKM','GAPDH','ACTB','HBB','HBA1','GYPB','BCL11A','ALAS2','TFRC','GYPA','CD34'] if g in counts.index]
print('\nLIBRARY SIZES\n'+libsize.to_string())
print('\nRAW COUNTS\n'+counts.loc[selected].to_string())
print('\nCPM\n'+cpm.loc[selected].round(2).to_string())
rows=[]
for g in selected:
 for sample in counts:
  rows.append({'gene':g,'sample':sample,'count':int(counts.loc[g,sample]),'library_size':int(libsize[sample]),'CPM':float(cpm.loc[g,sample]),'stage':stage[sample],'culture':sample.split('_')[1]})
pd.DataFrame(rows).to_csv(root/'analysis/tables/GSE289025_selected_gene_counts_cpm.csv',index=False)
print('\nPKLR nonbackground counts and CPM (zero in one of eight):')
print(cpm.loc['PKLR'].to_string())
print('\nPKLR/PKM count ratio',((counts.loc['PKLR']+.5)/(counts.loc['PKM']+.5)).round(5).to_dict())
# Explicit flag for the substantive weakness rather than an overfitted differential-expression analysis.
print('WARNING eight heterogeneous cultures; not replicate differentiation stages. No differential expression inference performed.')
pd.DataFrame({'sample':counts.columns,'accession':accessions,'title':titles,'stage':[stage[c] for c in counts], 'library_size':libsize.values}).to_csv(root/'analysis/tables/GSE289025_sample_design.csv',index=False)
