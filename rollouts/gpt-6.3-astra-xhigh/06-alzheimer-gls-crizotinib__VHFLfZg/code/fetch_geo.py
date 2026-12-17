from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,time,sys
root=Path('/app/analysis/raw'); root.mkdir(exist_ok=True)
items={
 'GSE118553':['matrix/GSE118553_series_matrix.txt.gz','suppl/GSE118553_non-normalized_data.txt.gz'],
 'GSE84422':['matrix/GSE84422-GPL96_series_matrix.txt.gz','matrix/GSE84422-GPL570_series_matrix.txt.gz'],
 'GSE138852':['matrix/GSE138852_series_matrix.txt.gz','suppl/GSE138852_counts.csv.gz','suppl/GSE138852_covariates.csv.gz'],
 'GSE157827':['matrix/GSE157827_series_matrix.txt.gz','suppl/filelist.txt'],
 'GSE92742':['suppl/GSE92742_Broad_LINCS_'+f+'_info.txt.gz' for f in ('sig','gene','pert')],
 'GSE70138':['suppl/GSE70138_Broad_LINCS_'+f+'_info_2017-03-06.txt.gz' for f in ('sig','gene','pert')],
}
urls=[]
for g,files in items.items():
 for f in files:
  urls.append((f'{g}_{f.split("/")[-1]}' if f.endswith('/filelist.txt') else f.split('/')[-1],f'https://ftp.ncbi.nlm.nih.gov/geo/series/{g[:-3]}nnn/{g}/{f}'))
for g in ('GPL96','GPL570','GPL10558'):
 urls.append((g+'.annot.gz', f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/{g[:-3]}nnn/{g}/annot/{g}.annot.gz' if len(g)>5 else f'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/{g}/annot/{g}.annot.gz'))
def fetch(t):
 fn,u=t; p=root/fn
 if p.exists():return
 for i in range(4):
  try:
   with requests.get(u,stream=True,timeout=(12,45)) as r:
    r.raise_for_status()
    with p.with_suffix('.part').open('wb') as out:
     for b in r.iter_content(2**19):out.write(b)
   p.with_suffix('.part').rename(p); print(fn,p.stat().st_size,flush=True);return
  except Exception as e: print(fn,i,e,flush=True);time.sleep(i+1)
with ThreadPoolExecutor(5) as pool:list(pool.map(fetch,urls))
