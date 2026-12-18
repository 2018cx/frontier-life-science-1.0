import pandas as pd,numpy as np,requests,os,io
from scipy import stats
# GSE161743 normalized gene counts
for name,url in [('GSE161743_norm.xlsx','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161743/suppl/GSE161743_201118-LCCC1214-genes.norm.xlsx'),('GSE161743_raw.xlsx','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE161nnn/GSE161743/suppl/GSE161743_201118-LCCC1214-genes.xlsx')]:
 path='/app/data/geo/'+name
 if not os.path.exists(path):
  r=requests.get(url,timeout=120); print(name,r.status_code,len(r.content)); open(path,'wb').write(r.content)
# inspect
for name in ['GSE161743_norm.xlsx','GSE161743_raw.xlsx']:
 p='/app/data/geo/'+name
 try:
  x=pd.ExcelFile(p); print(name,x.sheet_names)
  d=x.parse(x.sheet_names[0],header=None); print(d.shape); print(d.iloc[:5,:8].to_string())
 except Exception as e: print('ERR',e)
