import pandas as pd,numpy as np,re
from scipy.stats import spearmanr
meta=pd.read_csv('analysis/data/model_list_latest.csv.gz')
def norm(x):return re.sub('[^A-Z0-9]','',str(x).upper())
meta['key']=meta.model_name.map(norm);meta.ploidy=pd.to_numeric(meta.ploidy,errors='coerce')
with open('analysis/data/project_score2_binary.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for line in f:
  a=line.rstrip().split('\t')
  if a[1]=='BUB1':vals=[int(z) for z in a[3:]];break
b=pd.DataFrame({'key':[norm(n) for n in h[3:]],'bub1':vals}).groupby('key').bub1.mean()
mm=meta.dropna(subset=['key','ploidy']).groupby('key').agg(ploidy=('ploidy','mean'),mpm=('cancer_type',lambda s:s.astype(str).str.contains('Mesothelioma',case=False,na=False).any()))
mm['bub1']=b.reindex(mm.index);x=mm.dropna()
print('matched',len(x),'MPM',x.mpm.sum());print(spearmanr(x.ploidy,x.bub1));m=x[x.mpm];print(m.to_string());print('MPM unique bub1',m.bub1.unique())
