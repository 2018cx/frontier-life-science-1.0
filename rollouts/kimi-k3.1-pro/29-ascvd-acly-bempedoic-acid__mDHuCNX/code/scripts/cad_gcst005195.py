from pathlib import Path
import gzip
import re
import requests
import pandas as pd
root=Path('/app/analysis')
index='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005195/'
r=requests.get(index,timeout=45);r.raise_for_status()
(root/'data/cad/cad_study_index.html').write_text(r.text)
hrefs=re.findall(r'href="([^"]+)"',r.text)
entry=requests.get(index+'harmonised/',timeout=45);entry.raise_for_status();(root/'data/cad/harmonised_index.html').write_text(entry.text);hrefs += ['harmonised/'+x for x in re.findall(r'href="([^"]+)"',entry.text)]
print('ftp raw hrefs',hrefs)
files=[x for x in hrefs if any(t in x.lower() for t in ['cad_meta','harmonised','harmonized'])]
print('selected exact files',files)
for item in [x for x in hrefs if 'harmonised/' in x and not x.endswith('/')]:
 if not item or '?' in item:
  continue
 url=index+item
 dest=root/'data/cad'/('GCST005195_'+item.replace('/','_'))
 if item.endswith('/'):
  continue
 resp=requests.get(url,timeout=60)
 if resp.status_code!=200:
  print(item,resp.status_code,len(resp.content));continue
 dest.write_bytes(resp.content)
 print(item,resp.status_code,len(resp.content))
