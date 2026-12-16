from pathlib import Path
import tarfile,gzip,csv,io
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
p=Path('data/raw'); gs=['ADRB2','ADRB1','ADRB3','ACTA2','MYH11','CHRM3','PRKG1']
with gzip.open(p/'GSE38003_matrix.gz','rt') as f:
 meta={}
 for line in f:
  if line.startswith(('!Sample_geo_accession','!Sample_characteristics_ch1\t"health status')):
   vals=next(csv.reader([line],delimiter='\t'));meta[vals[0]]=vals[1:]
 groups=dict(zip(meta['!Sample_geo_accession'],[x.split(': ')[-1] for x in meta['!Sample_characteristics_ch1']]))
rows=[]
with tarfile.open(p/'GSE38003.tar') as t:
 for m in t:
  if not m.isfile(): continue
  raw=gzip.decompress(t.extractfile(m).read()).decode('utf-8-sig').splitlines(); start=next(i for i,l in enumerate(raw) if l.startswith('Gene  Name,')); data={}
  for a in csv.reader(raw[start+1:]):
   if len(a)<4 or not a[1].strip().isdigit(): continue
   assert a[0] not in data
   data[a[0]]=int(a[1])
  gsm=m.name.split('_')[0]; total=sum(data.values()); rows.append({'gsm':gsm,'group':groups[gsm],'total_mapped_table':total,**{g:data.get(g,0) for g in gs}})
df=pd.DataFrame(rows); print('GSE38003 table totals min,max',df.total_mapped_table.min(),df.total_mapped_table.max()); df.to_csv('analysis/tables/geo38003_counts.csv',index=False)
for g in gs:
 df[g+'_CPM']=df[g]/df.total_mapped_table*1e6
for k,x in df.groupby('group',sort=False):
 print(k,len(x))
 for g in gs: print(g,int((x[g]>0).sum()), 'median CPM',round(x[g+'_CPM'].median(),1))
a=df[df.group=='Atopic asthma']; b=df[df.group=='Atopic healthy control']; print('ADRB2 atopy matched, exploratory two-sided Mann-Whitney',mannwhitneyu(a.ADRB2_CPM,b.ADRB2_CPM)); print('ADRB2 case counts',list(a.ADRB2),'atopic control counts',list(b.ADRB2))
x=pd.read_csv(p/'GSE52778_expression.gz',sep=r'\s+',compression='gzip');print('GSE52778 selected genes and untreated FPKM'); print(x.loc[x.gene_id.isin(gs),['gene_id']+[c for c in x if c.startswith('Untreated_LL')]].to_string(index=False))
