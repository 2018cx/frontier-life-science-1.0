from pathlib import Path
import pandas as pd,numpy as np
raw=Path('/app/analysis/raw');out=Path('/app/analysis/results')
# retrieve like barcode zero control for all full dataset once if not already
p=raw/'GDSC2_raw/GDSC2_public_raw_data_27Oct23/GDSC2_public_raw_data_27Oct23.csv'
drugs=pd.read_csv(raw/'GDSC2_osimertinib_raw.csv')
wells=drugs[drugs.SANGER_MODEL_ID.isin(['SIDM01067','SIDM00237','SIDM00759','SIDM00745','SIDM00903'] )]
ids=set(wells.SANGER_MODEL_ID)
controls=[]
for c in pd.read_csv(p,chunksize=1000000):
 c=c[c.SANGER_MODEL_ID.isin(ids)]
 controls.append(c[c.TAG.eq('NC-0')])
control=pd.concat(controls)
rows=[]
for key,d in wells.groupby(['SANGER_MODEL_ID','BARCODE','CELL_LINE_NAME']):
 nc=control[control.BARCODE.eq(key[1])]
 # matched plate ping dependency; QC no matched control -> NaN not arbitrary
 plateau=nc.INTENSITY.median() if len(nc) else np.nan
 d=d.assign(matched_positive_plate_drugs=d.DRUGSET_ID.iloc[0],vehicle_intensity=plateau)
 d['normalized_to_DMSO']=d.INTENSITY/plateau
 d['n_vehicle_wells']=len(nc)
 rows.append(d)
r=pd.concat(rows)
r.to_csv(out/'GDSC2_raw_plate_normalized.tsv',sep='\t',index=False)
print(r[r.CELL_LINE_NAME.isin(['HCC-827','NCI-H1975','PC-14','NCI-H1650'])][['CELL_LINE_NAME','BARCODE','CONC','INTENSITY','vehicle_intensity','n_vehicle_wells','normalized_to_DMSO']].to_string(index=False))
print('missing matched controls',r.loc[r.n_vehicle_wells.eq(0),['SANGER_MODEL_ID','BARCODE']].drop_duplicates().to_string(index=False))
