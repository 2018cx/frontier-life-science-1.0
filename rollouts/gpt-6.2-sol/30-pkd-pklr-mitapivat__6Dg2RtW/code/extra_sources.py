from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
urls={
 'pk_r.gb':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000298.6&rettype=gb&retmode=text',
 'pk_l.gb':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_181871.4&rettype=gb&retmode=text',
 '8xfd_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/xf/8xfd/8xfd_validation.xml.gz',
 '9wdo_validation.xml.gz':'https://files.rcsb.org/pub/pdb/validation_reports/wd/9wdo/9wdo_validation.xml.gz',
}
def get(kv):
 k,u=kv;r=requests.get(u,timeout=20);print(k,r.status_code,len(r.content));r.raise_for_status();Path('data',k).write_bytes(r.content)
with ThreadPoolExecutor() as pool: list(pool.map(get,urls.items()))
