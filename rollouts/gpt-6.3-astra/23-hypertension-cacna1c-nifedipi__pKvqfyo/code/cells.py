import pandas as pd,numpy as np,gzip
with gzip.open('cor.gz','rt') as f:
 ids=next(f).strip().split('\t');total=np.zeros(len(ids));data={}
 for line in f:
  g,row=line.split('\t',1);a=np.fromstring(row,sep='\t');total+=a
  if g in 'MYH11 CNN1 TAGLN ACTA2 PTPRC VWF PECAM1 CACNA1C CACNA1D CACNA1S CACNA1H COL1A1'.split():data[g]=a
d=pd.DataFrame(data,index=ids);d['total']=total;d['batch']=[x.split('-')[-1] for x in ids];d.to_csv('cellsubset.csv');print(d.sum(numeric_only=True));print(d.total.describe());d=d[d.total>=500].copy();d['sm']=(d.MYH11>0)&(d.CNN1+d.TAGLN>0)&(d.PTPRC+d.VWF==0);d['control']=(d.MYH11==0)&(d.PTPRC+d.VWF>0)
for g in ['CACNA1C','CACNA1D','CACNA1S','CACNA1H','ACTA2','PECAM1']:
 if g not in d:continue
 for k in ['sm','control']:
  x=d[d[k]];print(g,k,len(x),(x[g]>0).sum(),x[g].sum()/x.total.sum()*1e6)
print(d[d.sm|d.control].groupby(['batch','sm']).apply(lambda x:pd.Series([len(x),x.CACNA1C.sum(),1e6*x.CACNA1C.sum()/x.total.sum()]),include_groups=False))
t=pd.read_table('gtex.gz',skiprows=2,index_col=1).drop(columns='Name');print(t.loc[['CACNA1C','CACNA1D','CACNA1S','MYH11'],t.columns.str.contains('Artery|Heart|Skeletal')].T)
