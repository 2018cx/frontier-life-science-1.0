from fetch_core import get
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
P=['8qyr','8qyq','9gz1','9gz2','9yp9','9yr7','9yop','9yrg']
with ThreadPoolExecutor() as e:list(e.map(get,[(p+'_validation.xml.gz',f'https://files.wwpdb.org/pub/pdb/validation_reports/{p[1:3]}/{p}/{p}_validation.xml.gz') for p in P]))
