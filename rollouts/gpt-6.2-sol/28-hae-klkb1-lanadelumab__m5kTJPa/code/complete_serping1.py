import json,requests,xml.etree.ElementTree as E
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
p=Path('analysis/raw'); ids=json.loads((p/'cv_SERPING1_AE.json').read_text())['esearchresult']['idlist']; seen={v.get('VariationID') for f in p.glob('vcv_SERPING1_AE*.xml') for v in E.parse(f).findall('VariationArchive')}; missing=[v for v in ids if v not in seen]; print('missing:',len(missing),flush=True)
def f(i):
 sub=missing[i:i+8]; n=f'vcv_SERPING1_AE_retry{i}.xml'; r=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',params=dict(db='clinvar',retmode='xml',rettype='vcv',id=','.join(f'VCV{int(v):09d}' for v in sub)),timeout=12); print(n,r.status_code,len(r.content),flush=True);r.raise_for_status();(p/n).write_bytes(r.content)
with ThreadPoolExecutor(3) as x:list(x.map(f,range(0,len(missing),8)))
