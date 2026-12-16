import glob,os,gzip,re
import numpy as np,pandas as pd
from scipy import stats
D='/app/data/geo/GSE236498/raw/'
rows=[]
prmt5_acc={'NM_001039619','NM_001282956','NM_001282953','NM_001282954','NM_006109','NM_001282955'}
for f in sorted(glob.glob(D+'*.gz')):
 name=os.path.basename(f).replace('.txt.gz','')
 m=re.search(r'(MCF-7|T47D)_(WT|RBKO)(\d)',name)
 cell,geno,rep=m.groups()
 total=0; rb=0; esr1=0; prmt5=0; nrows=0
 with gzip.open(f,'rt') as fh:
  for line in fh:
   p=line.rstrip('\n').split('\t'); acc=p[0]
   if acc.startswith('N_'): continue
   c=int(p[1]); total+=c;nrows+=1
   base=acc.split('.')[0]
   if base=='NM_000321': rb+=c
   if base=='NM_000125': esr1+=c
   if base in prmt5_acc: prmt5+=c
 rows.append({'sample':name,'cell':cell,'genotype':geno,'replicate':int(rep),'assigned_counts':total,'RB1_count':rb,'ESR1_count':esr1,'PRMT5_annotated_count':prmt5,'n_feature_rows':nrows})
x=pd.DataFrame(rows)
for g in ['RB1','ESR1','PRMT5_annotated']:
 x[g+'_cpm']=x[g+'_count']/x.assigned_counts*1e6
 x[g+'_log2cpm1']=np.log2(x[g+'_cpm']+1)
x.to_csv('/app/analysis/results/geo_rbko_wt_counts_summary.csv',index=False)
print(x.to_string(index=False))
for cell in ['MCF-7','T47D']:
 for gene in ['RB1','ESR1']:
  a=x[(x.cell==cell)&(x.genotype=='WT')][gene+'_log2cpm1'];b=x[(x.cell==cell)&(x.genotype=='RBKO')][gene+'_log2cpm1']
  print(cell,gene,'WT',a.tolist(),'RBKO',b.tolist(),'log2FC',b.mean()-a.mean(),'Welch p',stats.ttest_ind(b,a,equal_var=False).pvalue)
print('PRMT5 annotated total across all samples',x.PRMT5_annotated_count.sum())
