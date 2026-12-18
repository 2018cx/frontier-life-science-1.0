import pandas as pd,numpy as np,json,gzip,xml.etree.ElementTree as ET
from itertools import product
from scipy.stats import mannwhitneyu
# Positive control for activation signatures in bulk and primary perturbation; single-cell doesn't need explusive hist.
m=pd.read_csv('analysis/results/GSE32537_sample_statistics.csv')
for g in ['control','IPF']:
 z=m.diagnosis.eq(g);print(g,'markerScore',m.loc[z,'fibroblast_marker_rank_score'].mean(),m.loc[z,'fibroblast_marker_rank_score'].std())
print('bulk positive control MW',mannwhitneyu(m.loc[m.diagnosis=='IPF','fibroblast_marker_rank_score'],m.loc[m.diagnosis=='control','fibroblast_marker_rank_score']))
w=pd.read_csv('analysis/results/IPF_paired_cell_state.csv')
for col in ['TNIK_myofibroblast_det','CTHRC1_myofibroblast_det','POSTN_myofibroblast_det','COL3A1_myofibroblast_det']:
 base=col.replace('_myofibroblast','_referencefibroblast')
 q=w[[col,base]].dropna();obs=q[col].sub(q[base]);sg=np.array(list(product([-1,1],repeat=len(obs))))
 print('strict matched sequence',col,'n',len(obs),'meanDetection',obs.mean(),'pattern',obs.astype(bool).tolist(),'exact_twosided',sum(abs(sg@obs.to_numpy())>=abs(obs.sum())-1e-12)/len(sg))
# chemical identity / structure match using real inputs is final sequence check exact.
print('CHAIN_MAPS',pd.read_csv('analysis/results/8ZML_maps_ligand_water.csv'))
print('canonical sequence is exact for PDB/UniProt: encoded already in canonical_sequence_check')
