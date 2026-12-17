"""Download the experimental maps linked directly to four wwPDB coordinate files."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import requests,hashlib,gzip,struct
base=Path(__file__).resolve().parent
source=base/'source'

def fetch_map(pdb):
    record=MMCIF2Dict(str(source/(pdb+'.cif')))
    ed,=record['_pdbx_database_related.db_id']
    assert ed.startswith('EMD-')
    key=ed.split('-')[1]
    dest=source/f'emd_{key}.map.gz'
    link=f'https://files.wwpdb.org/pub/emdb/structures/{ed}/map/{dest.name}'
    if not dest.exists():
        with requests.get(link,stream=True,timeout=(10,75)) as r:
            r.raise_for_status()
            tmp=dest.with_suffix('.part')
            with tmp.open('wb') as out:
                for chunk in r.iter_content(1024**2):out.write(chunk)
            assert int(r.headers.get('Content-Length',tmp.stat().st_size))==tmp.stat().st_size
            tmp.rename(dest)
    with dest.open('rb') as f:sha=hashlib.file_digest(f,'sha256').hexdigest()
    with gzip.open(dest,'rb') as f:
        header=f.read(1024)
        print(pdb,ed,struct.unpack_from('<10i6f3i3f',header),struct.unpack_from('<3f',header,196),header[208:212],flush=True)
    return [pdb,ed,dest.name,dest.stat().st_size,sha,link]
with ThreadPoolExecutor(max_workers=2) as pool:
    jobs=[pool.submit(fetch_map,pdb) for pdb in ['6O2P','8EIQ','6MSM','8EIO']]
    with (base/'maps.tsv').open('w') as f:
        print('pdb','map','file','bytes','sha256','url',file=f,sep='\t')
        for job in jobs:
            if job.exception():print(job.exception())
            else:print(*job.result(),sep='\t',file=f)
