"""Validated raw regional GWAS read from downloaded final archives.
This checks the gene +/-25 kb, not all 16M ranges (the full counts include chr11).
A complete gzip reader is used after partial-range testing.
"""
import gzip,pandas as pd
for idx,trait in [(2,4080),(3,4079)]:
 d=[]
 with gzip.open(f'analysis/data/fetch_{idx}','rt') as f:
  h=next(f)
  for l in f:
   p=l.split('\t');v=p[0].split(':')
   if len(v)==4 and v[0]=='12' and 2079952-25000<=int(v[1])<=2802108+25000:
    if len(p)==11:d.append(l)
 data=pd.read_csv('analysis/data/CACNA1C_trait_'+str(idx)+'.raw.tsv',sep='\t')
 print(trait,'rows',len(d),'lead minimum t-statistic impossible; selecting signed maximum',data.loc[data.tstat.abs().idxmax()].to_dict())
 lead='12:2519416:C:T';print('common lead',data[data.variant==lead].to_dict('records'))
 print('Nsignif',sum(data.pval<5e-8))
