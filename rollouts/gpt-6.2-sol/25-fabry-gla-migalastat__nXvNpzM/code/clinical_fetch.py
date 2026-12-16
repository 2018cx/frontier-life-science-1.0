import requests,json,concurrent.futures,time,gzip
from pathlib import Path
p=Path('analysis'); d=p/'clinical_records';d.mkdir(exist_ok=True)
ids=json.loads((p/'search').read_text())['esearchresult']['idlist']
def fetch(item):
 i,items=item; out=d/f'{i:02}.xml.gz';
 if out.exists(): return
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
 for t in range(7):
  try:
   r=requests.get(u,params={'db':'clinvar','rettype':'vcv','retmode':'xml','id':','.join(items),'is_variationid':'1'},timeout=45); r.raise_for_status(); assert b'<VariationArchive ' in r.content
   out.write_bytes(gzip.compress(r.content,compresslevel=5)); print(i,len(items),len(r.content),flush=True); return
  except Exception as e: print(i,repr(e),flush=True);time.sleep(2+t)
 raise RuntimeError(i)
with concurrent.futures.ThreadPoolExecutor(3) as e: list(e.map(fetch, enumerate(ids[i:i+80] for i in range(0,len(ids),80))))
