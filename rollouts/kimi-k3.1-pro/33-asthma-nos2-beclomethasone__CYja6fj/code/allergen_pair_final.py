import gzip,csv,pandas as pd
from scipy.stats import ttest_rel,binomtest
m={}
with gzip.open('/app/data/GSE264325_series_matrix.txt.gz','rt',newline='') as f:
 for row in csv.reader(f,delimiter='\t'):
  if not row:continue
  if row[0]=='!Sample_title':m['title']=[x.strip('"') for x in row[1:]]
  if row[0]=='!Sample_characteristics_ch1' and row[1].strip('"').startswith(('visit: ','donor: ')):
   key=row[1].strip('"').split(':')[0]
   if len(row)==43:m[key]=[x.strip('"').split(': ',1)[1] for x in row[1:]]
tab=pd.DataFrame(m)
x=pd.read_csv('/app/data/allergen_BE_counts.csv.gz',index_col=0)
v=x.loc['ENSG00000007171'].reset_index(drop=True)
tab['normalized_NOS2']=v.values
assert len(tab)==len(v)
print('SAMPLE_TAB',tab.to_string())
res=[]
for donor,d in tab.groupby('donor'):
 if len(d.visit.unique())==2:
  pre=d[d.visit=='pre SBP-Ag'].normalized_NOS2.mean()
  post=d[d.visit=='post SBP-Ag'].normalized_NOS2.mean()
  res.append([donor,pre,post,post-pre])
res=pd.DataFrame(res,columns=['donor','pre','post','delta'])
print('ALLERGEN_PAIRED_TEST_N',len(tab),len(res),'delta_log2',res.delta.mean(),'t',ttest_rel(res.post,res.pre),'sign',binomtest(int((res.delta>0).sum()),len(res)),'positiveN',int((res.delta>0).sum()))
print(res.to_string())
tab.to_csv('/app/analysis/FINAL_allergen_sampleMatrix.csv');res.to_csv('/app/analysis/FINAL_allergen_paired.csv')
