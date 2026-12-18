import requests
u='https://ndownloader.figshare.com/files/46486231'
r=requests.get(u,headers={'Range':'bytes=0-20'},timeout=30);print('GUIDEMAP',r.status_code,r.headers.get('Content-Range'),r.content[:50])
import pandas as pd
p='/app/analysis/depmap24q2/AvanaGuideMap.csv'
d=pd.read_csv(p);print('GUIDEMAP',d.shape,d.columns.tolist())
print(d[d.Gene.str.contains('PRMT5',case=False,na=False)].to_string(index=False) if 'Gene' in d else d.iloc[:3].to_string())
print(d[d.query].head() if 'query' in d else '')
print('QC COLUMNS',pd.read_csv('/app/analysis/depmap24q2/AchillesScreenQCReport.csv',nrows=1).columns.tolist())
