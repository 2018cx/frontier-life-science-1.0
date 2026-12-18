import pandas as pd
raw='/app/data/GDSC1_public_raw_data_24Jul22.csv'
cols=pd.read_csv(raw,nrows=0).columns
print(cols.tolist())
out=[]
for i,c in enumerate(pd.read_csv(raw,chunksize=150000)):
 d=c[c.DRUG_ID.eq(1036)].copy();out.append(d)
 if i%5==0:print('chunk',i,'matched',sum(len(a) for a in out),flush=True)
v=pd.concat(out);v.to_csv('/app/analysis/gdsc_vemurafenib_wells.csv',index=False)
print('rows',len(v),'lines',v.CELL_LINE_NAME.nunique())
print(v[['CELL_LINE_NAME','MASTER_CELL_ID','COSMIC_ID']].drop_duplicates().to_string(index=False))
print('tags',v.TAG.value_counts())
print(v.head(30).to_string(index=False))
