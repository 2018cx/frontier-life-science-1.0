import requests
from pathlib import Path
from html.parser import HTMLParser
p=Path('/app/data/raw/geo')
class Links(HTMLParser):
 def __init__(self):super().__init__();self.links=[]
 def handle_starttag(self,t,attrs):
  a=dict(attrs)
  if t=='a' and 'href' in a:self.links.append(a['href'])
for g in ['GSE216458','GSE146103','GSE146102']:
 u=f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE{int(g[3:])//1000}nnn/{g}/suppl/'
 r=requests.get(u,timeout=60);q=Links();q.feed(r.text)
 print(g,r.status_code,q.links)
 for f in q.links:
  if f.endswith(('.gz','.csv','.txt')) and 'RAW' not in f:
   x=requests.get(u+f,timeout=180)
   print(f,x.status_code,len(x.content));(p/f).write_bytes(x.content)
for g in ['GSE216458']:
 f='GSE216458_rawcount_matrix.csv.gz'
 u='https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM6674nnn/GSM6674323/suppl/'
# a series file from above is enough; sample characteristics matrix is small
 r=requests.get(f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE216nnn/GSE216458/matrix/GSE216458_series_matrix.txt.gz',timeout=90)
 print('metadata matrix',r.status_code,len(r.content));(p/'GSE216458_series_matrix.txt.gz').write_bytes(r.content)
