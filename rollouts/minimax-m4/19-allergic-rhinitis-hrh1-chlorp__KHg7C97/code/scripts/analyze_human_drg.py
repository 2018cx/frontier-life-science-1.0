#!/usr/bin/env python3
"""Analyze GSE249746 deep single-soma human DRG RNA-seq for HRH1 localisation."""
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
RAW='/app/analysis/raw'; OUT='/app/analysis/out'
counts=pd.read_csv(f'{RAW}/GSE249746_counts.csv.gz').set_index('Unnamed: 0')
meta=pd.read_csv(f'{OUT}/GSE249746_cell_metadata.tsv',sep='\t').set_index('title')
assert set(meta.index)==set(counts.columns), (len(meta),counts.shape[1],len(set(meta.index)^set(counts.columns)))
counts=counts.loc[:,meta.index]
print('matrix_shape',counts.shape,'donors',sorted(meta['donor id'].unique()),'metadata_columns_aligned',True)
for g in ['HRH1','TRPV1','SCN10A','CALCA','TAC1','SST','SNAP25','RBFOX3','PIEZO2','MRGPRD','PTPRC','S100B']:
 print(g,'present',g in counts.index)
panel=[g for g in ['HRH1','TRPV1','SCN10A','CALCA','TAC1','SST','SNAP25','RBFOX3','PIEZO2','MRGPRD','PTPRC','S100B'] if g in counts.index]
X=counts.loc[panel].T
lib=counts.sum(axis=0)
meta=meta.join(X); meta['library_size']=lib
# Cell identity summaries.
rows=[]
for cid,d in meta.groupby('cell identity'):
 rows.append(dict(cell_identity=cid,n_cells=len(d),n_donors=d['donor id'].nunique(),hrh1_positive=int((d.HRH1>0).sum()),positive_fraction=float((d.HRH1>0).mean()),
                  hrh1_counts=int(d.HRH1.sum()),total_counts=int(d.library_size.sum()),hrh1_cpm=1e6*d.HRH1.sum()/d.library_size.sum()))
s=pd.DataFrame(rows).sort_values('positive_fraction',ascending=False)
s.to_csv(f'{OUT}/GSE249746_HRH1_cell_identity_summary.tsv',sep='\t',index=False)
print('\nCELL IDENTITY SUMMARY')
print(s.to_string(index=False))
# Donor x identity.
pb=[]
for (donor,cid),d in meta.groupby(['donor id','cell identity']):
 pb.append(dict(donor=donor,cell_identity=cid,n_cells=len(d),hrh1_positive=int((d.HRH1>0).sum()),positive_fraction=float((d.HRH1>0).mean()),hrh1_counts=int(d.HRH1.sum()),total_counts=int(d.library_size.sum()),hrh1_cpm=1e6*d.HRH1.sum()/d.library_size.sum()))
pb=pd.DataFrame(pb); pb.to_csv(f'{OUT}/GSE249746_HRH1_donor_identity_pseudobulk.tsv',sep='\t',index=False)
print('\nDONOR x IDENTITY (HRH1-containing rows)')
print(pb[pb.hrh1_positive>0].to_string(index=False))
# Neuronal cells only (exclude annotated glial contamination).
neu=meta[meta['cell identity']!='Glia.cont'].copy()
print('\nneuronal_cells',len(neu),'hrh1_positive',int((neu.HRH1>0).sum()),'fraction',float((neu.HRH1>0).mean()))
# Co-expression with TRPV1 and other markers, donor-stratified exact tables.
for g in ['TRPV1','SCN10A','CALCA','TAC1','SST']:
 if g not in neu: continue
 tab=pd.crosstab(neu.HRH1>0,neu[g]>0)
 odds,p=fisher_exact(tab.values)
 print(f'coexpression HRH1 x {g}: table={tab.values.tolist()} odds_ratio={odds:.3f} fisher_p={p:.3g}')
# Donor-level neuronal summaries.
rows=[]
for donor,d in neu.groupby('donor id'):
 rows.append(dict(donor=donor,n_neuronal_cells=len(d),hrh1_positive=int((d.HRH1>0).sum()),positive_fraction=float((d.HRH1>0).mean()),hrh1_cpm=1e6*d.HRH1.sum()/d.library_size.sum(),
                  trpv1_positive_fraction=float((d.TRPV1>0).mean()),hrh1_trpv1_double_positive=int(((d.HRH1>0)&(d.TRPV1>0)).sum()),
                  hrh1_positive_among_trpv1_positive=float((d.loc[d.TRPV1>0,'HRH1']>0).mean()),hrh1_positive_among_trpv1_negative=float((d.loc[d.TRPV1==0,'HRH1']>0).mean())))
ds=pd.DataFrame(rows); ds.to_csv(f'{OUT}/GSE249746_HRH1_donor_summary.tsv',sep='\t',index=False)
print('\nDONOR SUMMARY')
print(ds.to_string(index=False))
# Gene rank within neuronal cells.
sums=counts.loc[:,neu.index].sum(axis=1).sort_values(ascending=False)
print('\nHRH1 rank by raw count in neuronal cells',int(np.where(sums.index=='HRH1')[0][0]+1),'of',int((sums>0).sum()),'expressed genes; counts',int(sums['HRH1']),'total',int(sums.sum()),'cpm',1e6*sums['HRH1']/sums.sum())
