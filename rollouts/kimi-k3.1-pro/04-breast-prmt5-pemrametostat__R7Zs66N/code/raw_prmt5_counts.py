import pandas as pd,csv,numpy as np
r='/app/analysis/depmap24q2/'
gmap=pd.read_csv(r+'AvanaGuideMap.csv');sel=gmap[(gmap.Gene=='PRMT5 (10419)')&(gmap.UsedByChronos==True)&(gmap.nAlignments==1)&(gmap.DropReason.isna())]
guides=set(sel.sgRNA);print('PRMT5_GUIDES',sel.to_string(index=False))
header=pd.read_csv(r+'AvanaRawReadcounts.csv',nrows=0).columns.tolist()
chosen=[]
with open(r+'AvanaRawReadcounts.csv') as f:
 next(f)
 reader=csv.reader(f)
 for row in reader:
  if row[0] in guides:chosen.append(row)
counts=pd.DataFrame(chosen,columns=header).set_index('').apply(pd.to_numeric);assert set(counts.index)==guides
if counts.columns.str.lower().str.startswith('unnamed').any():counts=counts.loc[:,~counts.columns.str.lower().str.startswith('unnamed')]
counts=counts.loc[:,~counts.columns.duplicated()]
counts.T.to_pickle('/app/analysis/prmt5_raw_guide_counts.pkl')
counts.T.to_csv('/app/analysis/prmt5_raw_guide_counts.csv')
print('COUNTS_DIM',counts.shape);print(counts.to_string());print('COUNTS_STATS',counts.T.describe().to_string())
