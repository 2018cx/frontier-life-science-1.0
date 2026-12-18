import csv,gzip,json,math,statistics,pathlib,numpy as np
from scipy.stats import ttest_ind,mannwhitneyu
from statsmodels.stats import multipletests
from statsmodels.stats.multitest import multipletests
import pandas as pd,statsmodels.api as sm
root=pathlib.Path('/app/analysis/geo')
PRMT=set(json.load(open(root/'prmt5_verified_refseq.json'))['refseq']['rna'])
PRMT={x.split('.')[0] for x in PRMT if x.startswith('NM_')}
print('PRMT_SPLIT_REFSEQ',PRMT)
columns=[]
for p in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 x=[];tot=0;counts_target=[]
 id=p.name.split('_')[0];cell='MCF7' if 'MCF-7_' in p.name else 'T47D';condition='siNG' if '_siNG' in p.name else 'siPRMT5';replicate=int(p.name.split('_gene_counts')[0].split('_')[-1])
 with gzip.open(p,'rt') as f:
  r=csv.reader(f,delimiter='\t')
  for i,row in enumerate(r):
   if i<4:continue
   total=int(row[2]);tot+=total
   if row[0].split('.')[0] in PRMT:counts_target.append((row[0],total))
   if i>=4:x.append((row[0],total))
 # reverse protocol second is statistically appropriate even if uniform values suspicious low
 print('TARGET',id,counts_target)
 print('TOTAL',tot)
