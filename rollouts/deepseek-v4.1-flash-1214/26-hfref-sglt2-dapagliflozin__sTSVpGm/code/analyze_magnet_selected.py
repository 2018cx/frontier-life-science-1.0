#!/usr/bin/env python3
import gzip,csv,glob,os,json,statistics
import numpy as np
from scipy.stats import mannwhitneyu,ttest_ind
from pathlib import Path
sel={line.split('\t')[0].strip():line.split('\t')[1].strip() for line in open('/app/analysis/magnet_selected.tsv')}
# metadata
with gzip.open('/app/data/raw/GSE141910_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!Sample_title'): titles=[x.strip('"') for x in line.rstrip().split('\t')[1:]]
  elif line.startswith('!Sample_characteristics_ch1') and 'etiology:' in line: et=[x.strip('"').replace('etiology: ','') for x in line.rstrip().split('\t')[1:]]
meta=dict(zip(titles,et))
targets={'ENSG00000140675':'SLC5A2','ENSG00000100170':'SLC5A1','ENSG00000175206':'NPPA','ENSG00000120937':'NPPB'}
recs=[]
for label,fn in sel.items():
 p='/app/data/raw/magnet_GSE141910/'+fn
 if not os.path.exists(p):continue
 
 try: txt=gzip.open(p,'rt').read()
 except Exception as e: print('BAD',fn,e);continue
 vals={}
 for line in txt.splitlines()[1:]:
  parts=next(csv.reader([line]))
  if parts and parts[0] in targets:vals[targets[parts[0]]]=float(parts[1])
 recs.append((label,meta[label],vals))
print('n',len(recs),'groups',{x:sum(r[1]==x for r in recs) for x in set(r[1] for r in recs)})
for gene in targets.values():
 a=np.array([r[2][gene] for r in recs if r[1]=='Non-Failing Donor' and gene in r[2]])
 b=np.array([r[2][gene] for r in recs if r[1]=='Dilated cardiomyopathy (DCM)' and gene in r[2]])
 if len(a) and len(b):
  u,p=mannwhitneyu(a,b);t,pt=ttest_ind(a,b,equal_var=False);sp=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/(len(a)+len(b)-2));d=(b.mean()-a.mean())/sp
  print(gene,'donor',len(a),round(a.mean(),3),round(statistics.median(a),3),'DCM',len(b),round(b.mean(),3),round(statistics.median(b),3),'MWU_p',p,'t_p',pt,'Cohens_d',d)
json.dump(recs,open('/app/analysis/tables/magnet_selected_expr.json','w'))
