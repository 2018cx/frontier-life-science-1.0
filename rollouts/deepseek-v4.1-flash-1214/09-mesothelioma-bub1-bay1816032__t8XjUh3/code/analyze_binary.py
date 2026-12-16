import pandas as pd,re,numpy as np
from scipy.stats import fisher_exact
meta=pd.read_csv('analysis/data/model_list_latest.csv.gz')
mpm=meta[meta.cancer_type.astype(str).str.contains('Mesothelioma',case=False,na=False)].copy()
def norm(x):return re.sub('[^A-Z0-9]','',str(x).upper())
mpm_names={norm(n) for n in mpm.model_name.dropna()}
for s in mpm.synonyms.dropna():
 if not s.startswith('{'):
  for n in s.split(';'):mpm_names.add(norm(n))
with open('analysis/data/project_score2_binary.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  a=line.rstrip().split('\t')
  if a[1]=='BUB1': vals=a[3:];break
colnames=h[3:]
print('columns',len(colnames),'bub1 positive',sum(v=='1' for v in vals))
mpm_rows=[]
for j,(n,v) in enumerate(zip(colnames,vals)):
 if norm(n) in mpm_names:mpm_rows.append((n,v))
print('MPM matches',len(mpm_rows),mpm_rows)
a=sum(v=='1' for _,v in mpm_rows);b=len(mpm_rows)-a;c=sum(v=='1' and norm(n) not in mpm_names for n,v in zip(colnames,vals));d=sum(v!='1' and norm(n) not in mpm_names for n,v in zip(colnames,vals))
print('MPM',a,b,'other',c,d,'fisher two-sided',fisher_exact([[a,b],[c,d]],alternative='two-sided'))
# de-duplicate name columns conservatively but retain distinct duplicate Sanger/Broad records
