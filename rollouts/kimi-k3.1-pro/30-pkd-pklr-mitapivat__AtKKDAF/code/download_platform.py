import requests
from pathlib import Path
for url in ['https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570&targ=self&form=text&view=full','http://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz']:
 try:
  r=requests.get(url,timeout=90);print(url,r.status_code,len(r.content),r.headers.get('Content-Type'),r.text[:200] if len(r.content)<10000 else 'large')
  if r.status_code==200:
   Path('/app/data/raw/geo/GPL570_'+url.split('/')[-1].split('?')[0]).write_bytes(r.content);break
 except Exception as e:print(e)
