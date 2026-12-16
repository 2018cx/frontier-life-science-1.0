import requests,concurrent.futures, pathlib, json,zlib,struct
D=pathlib.Path('data'); idx=json.loads((D/'ucsc_exprMatrix.json').read_text()); u='https://cells.ucsc.edu/lung-pf-control/exprMatrix.bin'
G='TNIK COL1A1 COL3A1 POSTN ACTA2 CTHRC1 FN1 DCN LUM PDGFRA EPCAM PTPRC PECAM1 GAPDH RPLP0'.split()
def fetch(g):
 s,n=idx[g];e=s+n-1
 for i in range(4):
  try:
   q=u if not i else u+f'?gene={g}'
   r=requests.get(q,headers={'Range':f'bytes={s}-{e}'},timeout=12);print(g,r.status_code,len(r.content),r.headers.get('Content-Range'),flush=True)
   if r.status_code!=206 or len(r.content)!=n or not r.headers.get('Content-Range','').startswith(f'bytes {s}-{e}/'):continue
   b=zlib.decompress(r.content); print(g,len(b),b[:20],flush=True); (D/f'ucsc_{g}.bin').write_bytes(b);return
  except Exception as x: print(g,x,flush=True)
list(concurrent.futures.ThreadPoolExecutor(12).map(fetch,G))
