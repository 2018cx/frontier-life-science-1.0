import requests
from pathlib import Path
fid='46489633';url='https://ndownloader.figshare.com/files/'+fid
for attempt in range(15):
 try:
  r=requests.get(url,timeout=(20,300));print('attempt',attempt,'status',r.status_code,'length',len(r.content),flush=True)
  if r.status_code==200 and len(r.content)==101423128:
   Path('/app/data/depmap/HumagneRawReadcounts.csv').write_bytes(r.content);print('COMPLETE',flush=True);break
 except Exception as e:print(repr(e),flush=True)
