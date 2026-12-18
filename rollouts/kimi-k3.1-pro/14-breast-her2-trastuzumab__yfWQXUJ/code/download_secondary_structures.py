import requests
from pathlib import Path
for pdb in ['8PWH','8Q6J','22GC','22GE']:
 for try_ in range(5):
  try:
   r=requests.get('https://files.rcsb.org/download/'+pdb+'.cif',timeout=30)
   print(pdb,r.status_code,len(r.content),flush=True)
   if r.ok and len(r.content)>10000:
    Path('/app/data/pdb/'+pdb+'.cif').write_bytes(r.content);break
  except Exception as e:print(repr(e),flush=True)
