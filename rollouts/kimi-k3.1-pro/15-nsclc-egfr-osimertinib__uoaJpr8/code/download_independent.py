from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,time
root=Path('/app/analysis/raw')
urls={
 'Sanger_CRISPR_Score2.zip':'https://cog.sanger.ac.uk/cmp/download/raw_counts.zip',
 'PRISM_secondary_replicate_treatment_info.csv':'https://ndownloader.figshare.com/files/36794622',
 'PRISM_secondary_cell_line_info.csv':'https://ndownloader.figshare.com/files/36794589',
 'PRISM_secondary_treatment_info.csv':'https://ndownloader.figshare.com/files/36794619',
 'PRISM_secondary_mfi.csv':'https://ndownloader.figshare.com/files/36794562',
 'PRISM_secondary_lfc.csv':'https://ndownloader.figshare.com/files/36794616',
 'PRISM_secondary_readme.txt':'https://ndownloader.figshare.com/files/36794613',
 'DepMap_23Q4_README.txt':'https://ndownloader.figshare.com/files/43347678',
}
def download(item):
 name,url=item;out=root/name
 start=time.time()
 if not out.exists() or out.stat().st_size==0:
  with requests.get(url,stream=True,timeout=(30,300)) as r:
   print(name,r.status_code,flush=True);r.raise_for_status()
   with out.open('wb') as f:
    for part in r.iter_content(8*1024*1024): f.write(part)
 print(name,out.stat().st_size,round(time.time()-start,1),'secs',flush=True)
with ThreadPoolExecutor(max_workers=3) as pool: list(pool.map(download,urls.items()))
