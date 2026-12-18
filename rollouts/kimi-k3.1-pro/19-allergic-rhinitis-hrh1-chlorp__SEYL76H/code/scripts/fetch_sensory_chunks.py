from pathlib import Path
from concurrent.futures import ThreadPoolExecutor,as_completed
import requests,time
p=Path("/app/data/geo/GSE256435_direct/matrix.mtx.gz")
url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8098nnn/GSM8098535/suppl/GSM8098535_matrix.mtx.gz";block=4*1024*1024
def get(a):
 e=min(90373006,a+block)-1
 for i in range(20):
  try:
   r=requests.get(url,headers={"Range":f"bytes={a}-{e}"},timeout=(15,60));r.raise_for_status()
   if len(r.content)!=e-a+1:raise AssertionError((a,e,len(r.content)))
   print("done",a,e,flush=True)
   return a,r.content
  except Exception:
   if i==19:raise
   time.sleep(2)
with ThreadPoolExecutor(max_workers=6) as ex:
 chunks=[j.result() for j in [ex.submit(get,a) for a in range(9662464,90373006,block)]]
assert len(chunks)
with p.open("ab") as f:
 for a,chunk in chunks:
  assert f.tell()==a,(f.tell(),a)
  f.write(chunk)
assert p.stat().st_size==90373006,p.stat().st_size
print("FINISHED",p.stat().st_size)
