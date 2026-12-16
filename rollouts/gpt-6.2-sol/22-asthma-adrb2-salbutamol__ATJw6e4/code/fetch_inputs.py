import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests
p=Path('data/raw');p.mkdir(parents=True,exist_ok=True)
with open('analysis/inputs.tsv') as f:
    sources=list(csv.DictReader(f,delimiter='\t'))
def fetch(row):
    dest=p/row['local_file']
    if dest.exists(): return
    r=requests.get(row['url'],timeout=120);r.raise_for_status();dest.write_bytes(r.content)
    print(dest, len(r.content), flush=True)
with ThreadPoolExecutor(max_workers=8) as pool:
    list(pool.map(fetch,sources))
