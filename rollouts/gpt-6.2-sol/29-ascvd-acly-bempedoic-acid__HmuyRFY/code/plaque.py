import numpy as np,pandas as pd,re,gzip,csv
from pathlib import Path
from scipy.stats import ttest_1samp,t,wilcoxon
from collections import defaultdict
p=Path('data/raw');genes=['ACLY','SLC27A2','CD68','ACTA2','LDLR','HMGCR','GAPDH','PTPRC','MYH11'];probes=defaultdict(list)
with open(p/'plaq_annot2',encoding='utf-8') as f:
 for line in f:
  if line.startswith('ID\tGB_LIST\t'):break
 for row in csv.DictReader(f,fieldnames=line.rstrip().split('\t'),delimiter='\t'):
  if not re.fullmatch(r'\d+',row['ID']):continue
  g={y.split(' // ')[1] for y in (row['gene_assignment'] or '').split(' /// ') if len(y.split(' // '))>=3}
  for gene in g:
   if gene in genes and len(g)==1:probes[gene].append(row['ID'])
with gzip.open(p/'gse43292','rt') as f:
 for line in f:
  if line.startswith('!Sample_title'): titles=next(csv.reader([line],delimiter='\t'))[1:]
  if line.startswith('!series_matrix_table_begin'):break
 d=pd.read_csv(f,sep='\t',index_col=0,comment='!',low_memory=False)
ix={}
for i,s in enumerate(titles):
 m=re.fullmatch(r'Patient (\d+), (.+)',s.strip()); assert m
 ix[int(m[1]),m[2]]=i
n=len(ix)//2; a=[ix[k,'Atheroma plaque'] for k in range(1,n+1)];c=[ix[k,'Macroscopically intact tissue'] for k in range(1,n+1)]
vals=d.select_dtypes('number').to_numpy();print('matrix',vals.shape,'range and quantiles',np.nanmin(vals),np.nanmax(vals),np.nanpercentile(vals,[1,50,99]),'pairs',n)
print('probe mapping',dict(probes)); out=[]
for gene in genes:
 for probe in probes[gene]:
  if int(probe) not in d.index:continue
  row=d.loc[int(probe)].astype(float).to_numpy(); diff=row[a]-row[c]; ds=diff.std(ddof=1)/np.sqrt(n); z=[gene,probe,n,np.mean(row[c]),np.mean(row[a]),diff.mean(),diff.mean()-t.ppf(.975,n-1)*ds,diff.mean()+t.ppf(.975,n-1)*ds,ttest_1samp(diff,0).pvalue,wilcoxon(diff).pvalue,sum(diff>0)];out.append(z)
out=pd.DataFrame(out,columns='gene probe pairs control plaque difference low high paired_p signed_rank_p increased_pairs'.split());print(out.to_string(index=False));out.to_csv('analysis/tables/plaque.tsv',sep='\t',index=False)
