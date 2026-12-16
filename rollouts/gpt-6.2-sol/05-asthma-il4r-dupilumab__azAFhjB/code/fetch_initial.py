from concurrent.futures import ThreadPoolExecutor
import requests,pathlib
raw=pathlib.Path('/app/data/raw')
urls={x+'.cif':'https://files.rcsb.org/download/'+x+'.cif' for x in ['6WG8','6WGB','6WGJ','6WGK','6WGL','3BPL','3BPN','3BPO','1IAR']}
urls.update({'gwas_index':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006862/harmonised/','eqtl_index':'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/','eqtl6_index':'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/','GSE4302.txt.gz':'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE4nnn/GSE4302/matrix/GSE4302_series_matrix.txt.gz','P24394.fasta':'https://rest.uniprot.org/uniprotkb/P24394.fasta'})
def f(item):
 n,u=item
 try:
  r=requests.get(u,timeout=25); print(n,r.status_code,len(r.content),flush=True);r.raise_for_status();(raw/n).write_bytes(r.content)
 except Exception as e: print(n,e,flush=True)
with ThreadPoolExecutor(12) as p: list(p.map(f,urls.items()))
