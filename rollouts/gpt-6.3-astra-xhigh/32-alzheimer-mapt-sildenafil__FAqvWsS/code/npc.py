from pathlib import Path
import os,re,csv,numpy as np,pandas as pd,scipy.stats as st
from statsmodels.stats.multitest import multipletests
os.chdir(Path(__file__).resolve().parent)
focus='MAPT PDE5A DDIT3 HMOX1 SNAP25 SYT1'.split(); contrasts=[]
for num in ('292178','300610'):
 name='GSE'+num;df=pd.read_csv(name+'_TPM_joined.tab.gz',sep='\t');print(name,df.shape);df=df.set_index('Gene_Name').loc[focus].filter(regex='^TPM_');assert len(df)==len(focus)
 design=pd.DataFrame(df.columns.str.extract('^TPM_(.*?)_(.*?)_(\\d+)([ABC])$').values,columns=['line','condition','hour','rep'],index=df.columns);assert not design.isna().any().any();print(design.groupby(['hour','condition']).size());print('treatments',set(next(l[1:] for l in csv.reader(open(name+'.meta'),delimiter='\t') if l[1].startswith('treatment:'))));design['dose']=design.condition.str.extract('^(\\d+)',expand=False).fillna('0').astype('int64');d=design[design.condition!='basal'].join(df.T);d.to_csv('tables/'+name+'_extract.csv');avg=d.groupby(['hour','dose','line'])[focus].mean();assert d.groupby(['hour','dose','line']).size().eq(3).all()
 for h,i in avg.index.droplevel(2).unique():
  if i==0:continue
  diff=np.log2((avg.loc[(h,i)]+.1)/(avg.loc[(h,0)]+.1));print(h,i,'MAPT ratios by line',np.round(2**diff.MAPT,3).to_dict());
  for g in focus:
   vals=diff[g];contrasts.append([name,h,i,g,len(vals),(vals>0).sum(),vals.median(),st.wilcoxon(vals,method='exact').pvalue])
t=pd.DataFrame(contrasts,columns='set hour uM gene n up medianLog2 p'.split());t['q']=multipletests(t.p,method='fdr_bh')[1];print(t.round(4).to_string(index=False));t.to_csv('tables/npc.csv',index=False)
