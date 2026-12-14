import concurrent.futures
import hashlib
import pathlib
import random
import shutil
import time

import requests

url = 'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR568/000/SRR5682970/SRR5682970_1.fastq.gz'
target = pathlib.Path('/app/data/fastq_bulk/SRR5682970_1.fastq.gz')
parts_dir = target.with_suffix(target.suffix + '.parts')
expected_md5 = '09c80adde68ec039d96326982bb461e3'
size = target.stat().st_size
workers = 12
chunk = (size + workers - 1) // workers
ranges = [(i, start, min(size - 1, start + chunk - 1)) for i, start in enumerate(range(0, size, chunk))]

def md5(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()

def refresh(item):
    index, start, end = item
    old = parts_dir / f'{index:03d}'
    new = parts_dir / f'{index:03d}.new'
    expected_size = end - start + 1
    for attempt in range(8):
        try:
            with requests.get(url + f'?cb={random.random()}', headers={'Range': f'bytes={start}-{end}'}, stream=True, timeout=300) as response:
                if response.status_code != 206:
                    raise RuntimeError(f'status {response.status_code}')
                content_range = response.headers.get('Content-Range', '')
                if not content_range.startswith(f'bytes {start}-{end}/'):
                    raise RuntimeError(f'bad Content-Range {content_range}')
                with new.open('wb') as handle:
                    for block in response.iter_content(8 * 1024 * 1024):
                        if block:
                            handle.write(block)
            if new.stat().st_size != expected_size:
                raise RuntimeError(f'size {new.stat().st_size} != {expected_size}')
            old_md5 = md5(old)
            new_md5 = md5(new)
            if old_md5 == new_md5:
                new.unlink()
                return index, False, old_md5
            new.replace(old)
            return index, True, new_md5
        except Exception:
            new.unlink(missing_ok=True)
            if attempt == 7:
                raise
            time.sleep(2 + attempt)

started = time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
    results = list(executor.map(refresh, ranges))
print('refreshed parts', results, flush=True)
with target.open('wb') as out:
    for index, _, _ in ranges:
        part = parts_dir / f'{index:03d}'
        with part.open('rb') as handle:
            shutil.copyfileobj(handle, out, length=8 * 1024 * 1024)
observed = md5(target)
print('final_md5', observed, 'expected', expected_md5, 'elapsed', time.time() - started, flush=True)
if observed != expected_md5:
    raise RuntimeError('final MD5 mismatch')
