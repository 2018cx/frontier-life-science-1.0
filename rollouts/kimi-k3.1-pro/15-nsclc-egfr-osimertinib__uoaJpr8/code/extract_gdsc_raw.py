import pandas as pd
from pathlib import Path
p='/app/analysis/raw/GDSC2_raw/GDSC2_public_raw_data_27Oct23/GDSC2_public_raw_data_27Oct23.csv'
want_ids={'PC-9','HCC-827','HCC4006','NCI-H1975','H3255','PC-14','NCI-H1650','A549','NCI-H460','NCI-H1299','NCI-H358','NCI-H1666','NCI-H838'}
drugs=set();parts=[];controls=[]
for c in pd.read_csv(p,chunksize=1000000):
 d=c[c.DRUG_ID.isin([1332,1494,1919])]
 drugs.update(d.DRUG_ID.dropna().unique())
 parts.append(c[c.DRUG_ID.eq(1919)])
 a=c[c.CELL_LINE_NAME.isin(want_ids)]
 controls.append(a[a.DRUG_ID.isna()])
x=pd.concat(parts);x.to_csv('/app/analysis/raw/GDSC2_osimertinib_raw.csv',index=False)
pd.concat(controls).to_csv('/app/analysis/raw/GDSC2_selected_line_controls.csv',index=False)
print('rows',len(x),'models',x.SANGER_MODEL_ID.nunique(),'barcodes',x.BARCODE.nunique(),'drug IDs',drugs)
print(x.groupby(['DRUG_ID','ASSAY']).size())
print(x.groupby(['CELL_LINE_NAME','SANGER_MODEL_ID','BARCODE']).size().head(20))
