from pathlib import Path
import pandas as pd, numpy as np
import requests, csv
from scipy.stats import mannwhitneyu

models=pd.read_csv('/app/data/depmap_Model.csv')
meta=pd.read_csv('/app/data/prism_24q2_compounds.csv')
ids=meta[meta['Drug.Name'].eq('VEMURAFENIB')].IDs.tolist()
print('ids',ids)
f='/app/data/prism_23q2_lfc_collapsed.csv'
parts=[]
for frame in pd.read_csv(f,chunksize=200000):
 q=frame[frame.broad_id.isin(ids)]
 if len(q):parts.append(q)
 if frame.index.max()>0 and frame.index.max()%1000000<200000:print('read',frame.index.max(),flush=True)
x=pd.concat(parts)
print('drug rows',x.shape);print(x.head().to_string(index=False))
# Matrix identifiers and row_id semantics are checked against README in response report.
p='/app/data/prism_23q2_lfc.csv'
# Link row identifiers to the responding profiles then rejoin genotype using matrix in response long form.
# The collapsed release is ordered by row_id from cell-line data; cell meta row IDs supply cell identity, and broad_id IDs drug.
cm=pd.read_csv('/app/data/prism_24q2_cell_meta.csv')
print('cell meta columns',cm.columns.tolist(),cm.head().to_string(index=False))
print('row example',x.iloc[:,:12].to_string(index=False))
x.to_csv('/app/analysis/prism23q2_drug_collapsed.csv',index=False)
print('full source dims')
h=pd.read_csv(f,nrows=2);print(h.head().to_string(index=False))
qc=pd.read_csv('/app/data/prism_23q2_qc.csv',nrows=3);print('QC',qc.columns.to_list(),qc.head().to_string(index=False))
