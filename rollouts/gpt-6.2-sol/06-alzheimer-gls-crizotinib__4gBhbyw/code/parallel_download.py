from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,sys,os,time

def download(name,url,bs=2**21,n=20):
 p=Path('data/raw')/name
 if p.exists():return
 r=requests.get(url,headers={'Range':'bytes=0-0'},timeout=20);r.raise_for_status(); assert r.status_code==206
 size=int(r.headers['Content-Range'].split('/')[1]);print('parallel',name,size,flush=True)
 tmp=str(p)+'.ranges'; fd=os.open(tmp,os.O_WRONLY|os.O_CREAT|os.O_TRUNC,0o644);os.ftruncate(fd,size)
 def one(a):
  b=min(size,a+bs)-1
  for j in range(4):
   try:
    r=requests.get(url,headers={'Range':f'bytes={a}-{b}'},timeout=45);r.raise_for_status(); assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b}/{size}' and len(r.content)==b-a+1; os.pwrite(fd,r.content,a); return
   except Exception as e:
    if j==3: raise
 with ThreadPoolExecutor(n) as pool:list(pool.map(one,range(0,size,bs)))
 os.close(fd);os.rename(tmp,p);print('complete',name,size,flush=True)
if __name__=='__main__':
 b='https://sea-ad-single-cell-profiling.s3.amazonaws.com/Multiregion_2026/pseudobulk_objects/SEAAD_'; tail='_HIP_MEC_LEC_ITG_MTG_FI_STG_DFC_AnG_V1C_RNAseq_final-nuclei_pseudobulked.2026-06-22.h5ad'
 urls={c+'.h5ad':b+c+tail for c in ('Astrocyte','L4-IT','Immune','Oligodendrocyte')};urls['ad118.gz']='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118553/matrix/GSE118553_series_matrix.txt.gz'; urls['lin_files']=''
 with ThreadPoolExecutor() as pool:list(pool.map(lambda a:download(a,urls[a]),sys.argv[1:]))
