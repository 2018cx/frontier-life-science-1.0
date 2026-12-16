from pathlib import Path
import numpy as np,pandas as pd
D=Path('/app/data/raw/pride_pulldown');T=Path('/app/analysis/tables');p=D/'proteinGroups_resubmission.txt';d=pd.read_csv(p,sep='\t',low_memory=False); print(d.shape)
for k in ['Reverse','Potential contaminant','Only identified by site']:
 d=d[d[k].ne('+')]; print(k,len(d))
a=pd.DataFrame({f'LFQ_{i}{s}':d[f'LFQ intensity {i}{s}'].where(d[f'LFQ intensity {i}{s}']>0) for i in [1,2,3] for s in ['+','-']},index=d.index); a[['Majority protein IDs','Gene names']]=d[['Majority protein IDs','Gene names']];
for i in [1,2,3]:a[f'pair_lfc_{i}']=np.log2(a[f'LFQ_{i}+']/a[f'LFQ_{i}-']);
a['mean_lfc']=a[[f'pair_lfc_{i}' for i in [1,2,3]]].mean(axis=1);a['npaired']=a[[f'pair_lfc_{i}' for i in [1,2,3]]].notna().sum(axis=1); complete=a[a.npaired.eq(3)].sort_values('mean_lfc'); print('all paired ranks',len(complete),'median',complete.mean_lfc.median());print(complete[['Gene names','Majority protein IDs','mean_lfc']].head(10).round(4).to_string(index=False)); print(a[a['Gene names'].str.contains(r'\bPRMT\d|\b(?:WDR77|RIOK1|CLNS1A)\b',regex=True,na=False)].round(4).to_string(index=False)); a.to_csv(T/'pxd028138_lfq.csv',index=False)

for gene in ['PRMT5','WDR77','PRMT1']:
 for ix in a.index[(a['Gene names']==gene)&a.npaired.eq(3)]:
  rerun=[]  # no missing-value imputation
  prev=[float(a.loc[ix,f'pair_lfc_{i}']) for i in [1,2,3]]
  for i,stamp in [(1,'190124074358'),(2,'190124102741')]:
   v=d.loc[ix,f'LFQ intensity {i}-_{stamp}']; rerun.append(np.log2(a.loc[ix,f'LFQ_{i}+']/v) if v>0 else np.nan)
  print('alternate negative runs',gene,rerun,'original pair3',prev[-1],'mean',np.mean(rerun+[prev[-1]]))
