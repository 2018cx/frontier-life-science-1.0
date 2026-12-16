import requests, concurrent.futures, pathlib, sys
pairs=[('ad118.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE118nnn/GSE118553/matrix/GSE118553_series_matrix.txt.gz'),('msbb.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE844nnn/GSE84422/matrix/GSE84422-GPL570_series_matrix.txt.gz'),('lin701.soft','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE70138&targ=self&form=text&view=full'),('lin927.soft','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE92742&targ=self&form=text&view=full'),('sea_bucket.xml','https://sea-ad-single-cell-profiling.s3.amazonaws.com/?list-type=2'),('sigcom.js.html','https://maayanlab.cloud/sigcom-lincs/'),('rcsb_schema.json','https://search.rcsb.org/rcsbsearch/v2/metadata/schema')]
def fetch(pair):
 name,url=pair; p=pathlib.Path('data/raw')/name
 if p.exists():return
 try:
  with requests.get(url,timeout=45,stream=True) as r:
   r.raise_for_status(); t=p.with_suffix(p.suffix+'.tmp');
   with t.open('wb') as w:
    for b in r.iter_content(2**20): w.write(b)
   t.rename(p); print(name,p.stat().st_size,url,flush=True)
 except Exception as e: print(name,str(e),flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor() as pool: list(pool.map(fetch,pairs))
