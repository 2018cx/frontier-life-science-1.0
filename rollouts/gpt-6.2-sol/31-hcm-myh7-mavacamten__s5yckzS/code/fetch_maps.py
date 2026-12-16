from fetch_core import get
from concurrent.futures import ThreadPoolExecutor
mapping=['51720','73288','51719']
with ThreadPoolExecutor() as p:
 for f in p.map(get,[(f'emd_{x}.map.gz',f'https://ftp.ebi.ac.uk/pub/databases/emdb/structures/EMD-{x}/map/emd_{x}.map.gz') for x in mapping]):pass
