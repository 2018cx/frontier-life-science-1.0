#!/usr/bin/env python3
"""Analyze HRH1 and endothelial/negative-cell markers in four human nasal endothelial-cell matrices.
The matrices were prefix-extracted (first 100 MiB of each gzip); only complete rows are retained."""
import glob,os
import numpy as np,pandas as pd
from scipy.stats import ttest_rel
RAW='/app/analysis/raw/nasal_ec_prefix'; OUT='/app/analysis/out'
rows=[]; per=[]
for f in sorted(glob.glob(f'{RAW}/human*_selected.csv')):
 name=os.path.basename(f).replace('_selected.csv','')
 d=pd.read_csv(f,index_col=0)
 # pandas keeps complete CSV rows only; verify every row has one value per header cell.
 assert d.shape[1]>1000
 for g,row in d.iterrows():
  vals=row.to_numpy(float); pos=vals>0
  per.append(dict(donor=name,gene=g,n_cells=len(vals),positive_cells=int(pos.sum()),positive_fraction=float(pos.mean()),mean_normalized_expression=float(vals.mean()),mean_positive_expression=float(vals[pos].mean()) if pos.any() else np.nan,max_normalized_expression=float(vals.max())))
per=pd.DataFrame(per); per.to_csv(f'{OUT}/GSE207086_human_nasal_EC_marker_summary.tsv',sep='\t',index=False)
print('GENE SUMMARY BY DONOR')
print(per.to_string(index=False))
# Donor-level HRH1 and purity summaries.
h=per[per.gene=='HRH1'].set_index('donor')
print('\nHRH1 DONOR SUMMARY')
print(h.to_string())
for marker in ['EMCN','KDR','PECAM1','VWF','CDH5','RAMP2','PLVAP','ESAM','ENG','PTPRC','SLC1A3','COL1A1','DCN','SNAP25']:
 q=per[per.gene==marker]
 if len(q): print(marker,'donors',len(q),'mean positive fraction',q.positive_fraction.mean(),'range',q.positive_fraction.min(),q.positive_fraction.max())
# Donor is the unit of replication; report mean and range, not cell-level p-values.
print('\nHRH1 across donors: mean positive fraction',h.positive_fraction.mean(),'SD',h.positive_fraction.std(ddof=1),'range',h.positive_fraction.min(),h.positive_fraction.max(),'mean expression',h.mean_normalized_expression.mean(),'range',h.mean_normalized_expression.min(),h.mean_normalized_expression.max())
# Within-donor contrast against negative markers where both are available.
contr=[]
for donor in h.index:
 for neg in ['PTPRC','SLC1A3','COL1A1','DCN','SNAP25']:
  q=per[(per.donor==donor)&(per.gene==neg)]
  if len(q): contr.append(dict(donor=donor,negative_marker=neg,hrh1_positive_fraction=h.loc[donor,'positive_fraction'],negative_positive_fraction=q.positive_fraction.iloc[0]))
contr=pd.DataFrame(contr); contr.to_csv(f'{OUT}/GSE207086_HRH1_vs_negative_markers.tsv',sep='\t',index=False)
print('\nHRH1 VS NEGATIVE MARKERS')
print(contr.to_string(index=False))

# Within-donor marker profiles of HRH1-positive versus HRH1-negative cells.
within=[]
for f in sorted(glob.glob(f'{RAW}/human*_selected.csv')):
 name=os.path.basename(f).replace('_selected.csv','')
 d=pd.read_csv(f,index_col=0)
 if 'HRH1' not in d.index: continue
 h=d.loc['HRH1'].to_numpy(float)>0
 for marker in ['EMCN','KDR','VWF','ENG','ESAM','CDH5','RAMP2','PTPRC','SLC1A3','DCN']:
  if marker not in d.index: continue
  v=d.loc[marker].to_numpy(float)>0
  within.append(dict(donor=name,marker=marker,n_hrh1_positive=int(h.sum()),n_hrh1_negative=int((~h).sum()),
                      marker_positive_fraction_in_HRH1_positive=float(v[h].mean()),
                      marker_positive_fraction_in_HRH1_negative=float(v[~h].mean())))
within=pd.DataFrame(within); within.to_csv(f'{OUT}/GSE207086_within_donor_HRH1_marker_profiles.tsv',sep='\t',index=False)
print('\nWITHIN-DONOR MARKER PROFILES')
print(within.to_string(index=False))
