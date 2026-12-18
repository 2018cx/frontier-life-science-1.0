from pathlib import Path
import requests,json,time
from concurrent.futures import ThreadPoolExecutor
missing=json.load(open('/app/analysis/tcga_missing_full.json'))
print('missing n',len(missing),flush=True)
def dl(h):
 p=Path('/app/data/tcga')/(h['file_id']+'.tsv')
 for tr in range(10):
  try:
   r=requests.get('https://api.gdc.cancer.gov/data/'+h['file_id'],timeout=(20,180))
   print(h['file_id'],r.status_code,len(r.content),flush=True)
   if r.status_code==200 and len(r.content)==h['file_size']:
    p.write_bytes(r.content);return 'OK'
  except Exception as e:print('retry',h['file_id'],repr(e)[:140],flush=True)
 return 'FAIL'
with ThreadPoolExecutor(max_workers=6) as ex:print(list(ex.map(dl,missing)),flush=True)
