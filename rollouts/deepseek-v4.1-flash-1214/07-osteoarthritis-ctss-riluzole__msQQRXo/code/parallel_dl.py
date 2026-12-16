import sys
import os
import requests
import concurrent.futures
import time
import math
import shutil

sys.path.insert(0, '/app/analysis')
import ncbi_http


def head_size(url):
    r = requests.head(url, timeout=60)
    r.raise_for_status()
    return int(r.headers['Content-Length'])


def get_chunk(args):
    url, start, end, path = args
    want = end - start + 1
    for attempt in range(5):
        try:
            with requests.get(
                url,
                headers={'Range': f'bytes={start}-{end}'},
                stream=True,
                timeout=(30, 300),
            ) as r:
                if r.status_code != 206:
                    raise RuntimeError(f'range status {r.status_code}')
                got = 0
                with open(path, 'wb') as f:
                    for block in r.iter_content(1024 * 1024):
                        f.write(block)
                        got += len(block)
            if got == want:
                return path, got
            raise RuntimeError(f'got {got} expected {want}')
        except Exception:
            if attempt == 4:
                raise
            time.sleep(1 + attempt)


def download(url, dest, workers=12):
    size = head_size(url)
    if os.path.exists(dest) and os.path.getsize(dest) == size:
        return 'cached', size
    tmp = dest + '.parts'
    os.makedirs(tmp, exist_ok=True)
    n = max(1, min(workers, math.ceil(size / (2 * 1024 * 1024))))
    step = math.ceil(size / n)
    jobs = []
    for i in range(n):
        start = i * step
        end = min(size - 1, (i + 1) * step - 1)
        if start <= end:
            jobs.append((url, start, end, f'{tmp}/{i:03d}'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=n) as ex:
        list(ex.map(get_chunk, jobs))
    with open(dest + '.part', 'wb') as out:
        for job in jobs:
            with open(job[3], 'rb') as f:
                shutil.copyfileobj(f, out, 8 * 1024 * 1024)
    actual = os.path.getsize(dest + '.part')
    if actual != size:
        raise RuntimeError(f'assembled {actual} != {size}')
    os.replace(dest + '.part', dest)
    shutil.rmtree(tmp)
    return 'ok', size


if __name__ == '__main__':
    files = {
        'GSE104782_Table_Cell_quality_information_and_clustering_information.xlsx': 'GSE104782',
        'GSE324993_counts_matrix.csv.gz': 'GSE324993',
    }
    for filename, accession in files.items():
        url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{accession[:-3]}nnn/{accession}/suppl/{filename}'
        dest = '/app/data/raw/' + filename
        try:
            print(filename, download(url, dest), flush=True)
        except Exception as e:
            print(filename, 'ERROR', repr(e), flush=True)
