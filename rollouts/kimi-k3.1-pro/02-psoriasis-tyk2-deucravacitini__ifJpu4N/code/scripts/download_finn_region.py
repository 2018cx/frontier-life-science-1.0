from pathlib import Path
import requests,gzip
p=Path('/app/data/raw/finngen')
base='https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/'
files=['finngen_R12_L12_PSORIASIS.gz','finngen_R12_L12_PSORIASIS.gz.tbi','finngen_R12_L12_PSORI_VULG.gz.tbi']
for f in files:
 with requests.get(base+f,timeout=60,stream=True) as r:
  print(f,r.status_code,r.headers.get('Content-Length'),flush=True)
  if not r.ok:continue
  with (p/f).open('wb') as out:
   for b in r.iter_content(8*1024*1024):
    out.write(b)
print('done',[(x.name,x.stat().st_size) for x in p.iterdir()])
