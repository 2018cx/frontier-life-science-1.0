import os
import sys
import math
import time
import shutil
import requests
import concurrent.futures

sys.path.insert(0, '/app/analysis')
import ncbi_http


def size_of(url):
    r = requests.head(url, timeout=60)
    r.raise_for_status()
    return int(r.headers['Content-Length'])


def fetch_chunk(args):
    url, start, end, path = args
    want = end - start + 1
    if os.path.exists(path) and os.path.getsize(path) == want:
        return path, want, 'cached'
    for attempt in range(10):
        try:
            with requests.get(
                url,
                headers={'Range': f'bytes={start}-{end}'},
                stream=True,
                timeout=(30, 600),
            ) as r:
                if r.status_code == 503:
                    raise RuntimeError('HTTP 503')
                if r.status_code != 206:
                    raise RuntimeError(f'range status {r.status_code}')
                got = 0
                with open(path + '.tmp', 'wb') as f:
                    for block in r.iter_content(1024 * 512):
                        if block:
                            f.write(block)
                            got += len(block)
            if got != want:
                raise RuntimeError(f'got {got} expected {want}')
            os.replace(path + '.tmp', path)
            return path, want, 'ok'
        except Exception as e:
            if attempt == 9:
                raise
            time.sleep(min(60, 3 * (attempt + 1)))


def resume(url, dest):
    total = size_of(url)
    if os.path.exists(dest) and os.path.getsize(dest) == total:
        return total
    parts = dest + '.parts'
    os.makedirs(parts, exist_ok=True)
    n = 12
    step = math.ceil(total / n)
    jobs = []
    for i in range(n):
        start = i * step
        end = min(total - 1, (i + 1) * step - 1)
        if start <= end:
            jobs.append((url, start, end, f'{parts}/{i:03d}'))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for result in concurrent.futures.as_completed([ex.submit(fetch_chunk, j) for j in jobs]):
            print(result.result(), flush=True)
    with open(dest + '.part', 'wb') as out:
        for job in jobs:
            with open(job[3], 'rb') as f:
                shutil.copyfileobj(f, out, 8 * 1024 * 1024)
    assert os.path.getsize(dest + '.part') == total
    os.replace(dest + '.part', dest)
    shutil.rmtree(parts)
    return total


filename = 'GSE324993_counts_matrix.csv.gz'
url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE324nnn/GSE324993/suppl/{filename}'
print(resume(url, '/app/data/raw/' + filename), flush=True)
