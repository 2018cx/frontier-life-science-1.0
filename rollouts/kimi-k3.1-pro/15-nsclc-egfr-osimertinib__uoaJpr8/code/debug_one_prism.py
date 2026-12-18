from pathlib import Path
import pandas as pd,numpy as np
raw=Path('/app/analysis/raw')
meta=pd.read_csv(raw/'PRISM_secondary_replicate_treatment_info.csv');o=meta[(meta.name=='osimertinib')&(meta.screen_id=='MTS010')&meta.detection_plate.str.contains('_P4')]
v=meta[(meta.screen_id=='MTS010')&meta.perturbation_type.str.contains('vehicle',case=False,na=False)]
x=pd.read_csv(raw/'PRISM_secondary_mfi.csv',index_col='Unnamed: 0',usecols=['Unnamed: 0']+o.column_name.tolist()+v.column_name.tolist())
lines=pd.read_csv(raw/'PRISM_secondary_cell_line_info.csv',index_col='row_name').dropna(subset=['depmap_id','ccle_name']);lines['row_name']=lines.index
for i,row in enumerate(x.index):
 print(i,row,row in lines.row_name.values,flush=True)
 if row not in lines.row_name.values:continue
 for _,well in o.iterrows():
  paired=v[v.detection_plate==well.detection_plate].column_name
  vh=x.loc[row,paired].astype(float).median();obs=x.loc[row,well.column_name]
  if not np.isfinite(vh) or vh<=0:continue
  rowvals=[lines.loc[row,'depmap_id'],lines.loc[row,'ccle_name'],lines.loc[row,'primary_tissue'],lines.loc[row,'tertiary_tissue'],lines.loc[row,'passed_str_profiling'],well.detection_plate,well.dose,float(obs),vh,len(paired),np.log2((obs+1)/(vh+1))]
print('rows and complete script')
