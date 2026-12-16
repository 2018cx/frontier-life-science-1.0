from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
root=Path('/app/data/raw'); root.mkdir(parents=True,exist_ok=True)
fig='https://ndownloader.figshare.com/files/'
geo='https://ftp.ncbi.nlm.nih.gov/geo/series/'
urls={'Model.csv':fig+'46489732','Hotspot.csv':fig+'46500379','Effect.csv':fig+'46489063','Mutations.csv':fig+'46500367', 'GSE50509.gz':geo+'GSE50nnn/GSE50509/matrix/GSE50509_series_matrix.txt.gz','GSE24862.gz':geo+'GSE24nnn/GSE24862/matrix/GSE24862_series_matrix.txt.gz','GSE20051.gz':geo+'GSE20nnn/GSE20051/matrix/GSE20051_series_matrix.txt.gz','skcm.tar.gz':'https://cbioportal-datahub.s3.amazonaws.com/skcm_tcga_pan_can_atlas_2018.tar.gz'}
urls.update({x+'.cif':'https://files.rcsb.org/download/'+x+'.cif' for x in ('3OG7','3OG6','3C4C','3C4D','4RZV','5JRQ','6U2G')})
def dl(t):
 name,url=t; out=root/name
 if out.exists():return
 try:
  with requests.get(url,stream=True,timeout=45) as r:
   r.raise_for_status(); tmp=out.with_suffix(out.suffix+'.partial')
   with tmp.open('wb') as f:
    for b in r.iter_content(1024*1024):f.write(b)
   tmp.rename(out); print(name,out.stat().st_size,flush=True)
 except Exception as e:print(name,e,flush=True)
if __name__=='__main__':
 import sys
 if len(sys.argv)>1: urls={k:v for k,v in urls.items() if k in sys.argv[1:]}
 with ThreadPoolExecutor(max_workers=12) as ex:list(ex.map(dl,urls.items()))
