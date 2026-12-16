import pandas as pd,numpy as np,re
from scipy.stats import spearmanr
meta=pd.read_csv('analysis/data/model_list_latest.csv.gz')
def norm(x):return re.sub('[^A-Z0-9]','',str(x).upper())
meta['key']=meta.model_name.map(norm);meta.ploidy=pd.to_numeric(meta.ploidy,errors='coerce')
# Collapse duplicate model records; restrict groups with usable ploidy and one unambiguous ploidy.
mm=meta.dropna(subset=['key','ploidy']).groupby('key').agg(ploidy=('ploidy','mean'),mpm=('cancer_type',lambda s:s.astype(str).str.contains('Mesothelioma',case=False,na=False).any()))
with open('analysis/data/project_score2_binary.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  a=line.rstrip().split('\t')
  if a[1]=='BUB1':break
b={norm(n):int(v) for n,v in zip(h[3:],a[3:])}
mm['bub1']=pd.Series(b).reindex(mm.index);x=mm.dropna(subset=['bub1'])
print('matched models',len(x),'MPM',int(x.mpm.sum()),'unique ploidy',x.ploidy.nunique(),'unique BUB1',x.bub1.nunique())
print('all Spearman',spearmanr(x.ploidy,x.bub1))
m=x[x.mpm].copy();print('MPM');print(m.to_string());print('MPM Spearman',spearmanr(m.ploidy,m.bub1) if m.bub1.nunique()>1 else 'undefined; all BUB1 positive')
print('positive ploidy medians',x.groupby('bub1').ploidy.agg(['count','median','mean']))
