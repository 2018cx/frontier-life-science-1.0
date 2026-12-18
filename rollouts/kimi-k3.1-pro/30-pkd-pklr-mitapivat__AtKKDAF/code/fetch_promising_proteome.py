from pathlib import Path
import requests,time
root=Path('/app/data/raw/geo')
for gse in ['GSE86912','GSE74053','GSE317453','GSE115348','GSE14588']:
 for suffix,url in [('meta','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+gse+'&targ=self&form=text&view=full'),('supp',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{gse[:4]}nnn/{gse}/suppl/')]:
  r=requests.get(url,timeout=60)
  (root/f'{gse}_{suffix}.txt').write_bytes(r.content)
  if suffix=='supp':print(gse,r.status_code,r.text[r.text.find('<pre>'):r.text.find('</pre>')+6] if '<pre>' in r.text else r.text[:900])
 time.sleep(.5)
