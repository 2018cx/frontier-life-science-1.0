import requests
from pathlib import Path
from bs4 import BeautifulSoup
base=Path('/app/analysis')
s=BeautifulSoup((base/'pain2025.html').read_text(),'html.parser')
for a in s.find_all('a',href=True):
 u=a['href']
 if 'MediaObjects/41467_2025_63782_MOESM' in u and ('MOESM7_' in u or 'MOESM1_' in u):
  r=requests.get(u,timeout=120);r.raise_for_status()
  path=base/u.split('/')[-1];path.write_bytes(r.content);print(path,len(r.content),u)
