import requests,json,zlib,numpy as np
from concurrent.futures import ThreadPoolExecutor,as_completed
jsondata=__import__('json')
off=json.load(open('analysis/data/UCSC_GSE135893_expr_offsets.json'))
base='https://cells.ucsc.edu/lung-pf-control/'
genes=['TNIK','COL1A1','COL3A1','ACTA2','CTHRC1','POSTN','FAP','PDGFRA','THY1','MKI67','MAP4K4','TAOK1','TAOK2','TAOK3','MAP4K1','MAP4K2','MAP4K3','MAP4K5']
def get(g):
 start,size=off[g]
 r=requests.get(base+'exprMatrix.bin',headers={'Range':f'bytes={start}-{start+size-1}'},timeout=(5,20));r.raise_for_status()
 raw=zlib.decompress(r.content);ndesc=int.from_bytes(raw[:2],'little');desc=raw[2:2+ndesc].decode();body=raw[2+ndesc:]
 assert len(body)==457584 and desc==g,(g,len(body),desc)
 values=np.frombuffer(body,dtype='<u4')
 print(g,len(values),np.count_nonzero(values),sum(values),flush=True)
 return g,values
with ThreadPoolExecutor(max_workers=6) as ex:
 fs=[ex.submit(get,g) for g in genes]
 for f in fs:
  g,values=f.result();np.save('analysis/data/GSE135893_'+g+'_raw_counts.npy',values)
