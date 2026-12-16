from fetch import *
u='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE135nnn/GSE135893/suppl/GSE135893_matrix.mtx.gz'
with requests.get(u,stream=True,timeout=240) as r:
 print(r.status_code,r.headers.get('Content-Length'),flush=True);r.raise_for_status()
 with open('matrix.gz','wb') as f:
  for x in r.iter_content(1024**2):f.write(x)
