"""Fetch all 21 named raw GSE19182 CEL files from NCBI GEO FTP."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import time
import requests

ROOT=Path('/app/data/raw/gse19182')
BASE='https://ftp.ncbi.nlm.nih.gov/geo/samples'


def fetch(accession,name):
    output=ROOT/f'{accession}_{name}.CEL.gz'
    if output.exists() and output.stat().st_size>1_000_000:return output
    final=f'{name}_Chami'
    url=f'{BASE}/{accession[:-3]}nnn/{accession}/suppl/{accession}_920805_{final}.CEL.gz'
    partial=ROOT/f'{accession}_{name}.CEL.partial'
    for attempt in range(5):
        try:
            response=requests.get(url,stream=True,timeout=(30,180))
            response.raise_for_status()
            with partial.open('wb') as handle:
                for block in response.iter_content(1024*1024):
                    handle.write(block)
            print('FETCHED',name,partial.stat().st_size,flush=True)
            assert partial.stat().st_size>1_000_000
            partial.replace(output)
            print('FETCHED',accession,name,output.stat().st_size,flush=True)
            return output
        except Exception as error:
            print('RETRY',name,error,flush=True)
            time.sleep(1)
    raise RuntimeError(name)


def fetch_all():
    with gzip.open('/app/data/raw/GSE19182_family.soft.gz','rt') as file:
        titles=[x.split('=',1)[1].strip() for x in file if x.startswith('!Sample_title')]
    assert len(titles)==21
    samples=[(f'GSM{475535+i}',name) for i,name in enumerate(titles)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(lambda sample: fetch(*sample),samples))
    assert len(results)==21


if __name__=='__main__':fetch_all()
