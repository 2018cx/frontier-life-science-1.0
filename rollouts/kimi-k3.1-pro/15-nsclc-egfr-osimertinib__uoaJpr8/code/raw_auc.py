import pandas as pd,numpy as np
from pathlib import Path
x=pd.read_csv('/app/analysis/results/GDSC2_raw_plate_normalized.tsv',sep='\t')
def auc(d):
 d=d.sort_values('CONC');return np.trapezoid(d.normalized_to_DMSO,d.CONC.map(np.log10))/(np.log10(d.CONC.max())-np.log10(d.CONC.min()))
r=x.groupby(['CELL_LINE_NAME','SANGER_MODEL_ID','BARCODE']).apply(lambda d:pd.Series({'raw_AUC':auc(d),'controls_n':d.n_vehicle_wells.mean()}),include_groups=False).reset_index()
r.to_csv('/app/analysis/results/GDSC_raw_AUC_screenAverages.tsv',sep='\t',index=False)
print(r.groupby(['CELL_LINE_NAME','SANGER_MODEL_ID']).raw_AUC.agg(['mean','std','count']).to_string())
print('median drug response between 0.1 / 1.0 uM for selected')
print(x[x.CONC.isin([.100017563084078,1.0])].groupby(['CELL_LINE_NAME','CONC']).normalized_to_DMSO.agg(['median','min','max']).to_string())
