import concurrent.futures
import hashlib
import pathlib
import random
import shutil
import sys
import time

import requests

url = sys.argv[1]
target = pathlib.Path(sys.argv[2])
expected_md5 = sys.argv[3] if len(sys.argv) > 3 else None
expected_size = int(sys.argv[4]) if len(sys.argv) > 4 else None
parts_dir = target.with_suffix(target.suffix + '.parts')
parts_dir.mkdir(parents=True, exist_ok=True)
target.parent.mkdir(parents=True, exist_ok=True)

head = requests.head(url, timeout=120)
head.raise_for_status()
size = int(head.headers.get('Content-Length', '0'))
if expected_size and size != expected_size:
    raise ValueError(f'Content-Length {size} != expected {expected_size}')
if not size:
    raise RuntimeError('Server did not provide Content-Length')
workers = 12
chunk = (size + workers - 1) // workers
ranges = [(i, start, min(size - 1, start + chunk - 1)) for i, start in enumerate(range(0, size, chunk))]

def fetch(item):
    index, start, end = item
    part = parts_dir / f'{index:03d}'
    expected_part_size = end - start + 1
    if part.exists() and part.stat().st_size == expected_part_size:
        return part
    for attempt in range(6):
        try:
            with requests.get(url + f'?cb={random.random()}', headers={'Range': f'bytes={start}-{end}'}, stream=True, timeout=300) as response:
                if response.status_code != 206:
                    raise RuntimeError(f'Range request returned {response.status_code}')
                content_range = response.headers.get('Content-Range', '')
                if not content_range.startswith(f'bytes {start}-{end}/'):
                    raise RuntimeError(f'Bad Content-Range {content_range}')
                with part.open('wb') as handle:
                    for block in response.iter_content(8 * 1024 * 1024):
                        if block:
                            handle.write(block)
            if part.stat().st_size != expected_part_size:
                raise RuntimeError(f'Part {index} size {part.stat().st_size} != {expected_part_size}')
            return part
        except Exception:
            part.unlink(missing_ok=True)
            if attempt == 5:
                raise
            time.sleep(2 + attempt)

started = time.time()
with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as executor:
    parts = list(executor.map(fetch, ranges))
with target.open('wb') as out:
    for part in parts:
        with part.open('rb') as handle:
            shutil.copyfileobj(handle, out, length=8 * 1024 * 1024)
if target.stat().st_size != size:
    raise RuntimeError(f'Final size {target.stat().st_size} != {size}')
digest = hashlib.md5()
with target.open('rb') as handle:
    for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
        digest.update(block)
if expected_md5 and digest.hexdigest() != expected_md5:
    raise RuntimeError(f'MD5 {digest.hexdigest()} != {expected_md5}')
print(f'downloaded {size} bytes in {time.time()-started:.1f}s; md5={digest.hexdigest()}')
for part in parts:
    part.unlink(missing_ok=True)
parts_dir.rmdir()
