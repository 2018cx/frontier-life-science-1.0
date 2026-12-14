import concurrent.futures
import sys
import time
from pathlib import Path

import requests

accession = sys.argv[1]
url = sys.argv[2]
total_size = int(sys.argv[3])
chunk_size = 8 * 1024 * 1024
output_dir = Path('/app/analysis/chunks') / accession
output_dir.mkdir(parents=True, exist_ok=True)
ranges = [(start, min(start + chunk_size - 1, total_size - 1)) for start in range(0, total_size, chunk_size)]


def fetch(item):
    index, (start, end) = item
    path = output_dir / f'{index:04d}.part'
    expected = end - start + 1
    if path.exists() and path.stat().st_size == expected:
        return index, expected, 'cached'
    for attempt in range(6):
        try:
            response = requests.get(url, headers={'Range': f'bytes={start}-{end}'}, timeout=(30, 120))
            response.raise_for_status()
            if len(response.content) != expected:
                raise RuntimeError(f'chunk {index}: expected {expected}, got {len(response.content)}')
            path.write_bytes(response.content)
            return index, expected, 'downloaded'
        except Exception as error:
            if attempt == 5:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError(f'chunk {index} failed')


with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
    results = list(pool.map(fetch, enumerate(ranges)))
print(accession, 'chunks', len(results), 'bytes', sum(item[1] for item in results))
for index, start, end in [(i, *ranges[i]) for i in range(len(ranges))]:
    path = output_dir / f'{index:04d}.part'
    if path.stat().st_size != end - start + 1:
        raise RuntimeError(f'chunk {index} size mismatch')
combined = Path('/app/analysis') / f'{accession}.tsv.gz'
with combined.open('wb') as handle:
    for index in range(len(ranges)):
        handle.write((output_dir / f'{index:04d}.part').read_bytes())
print('combined', combined, combined.stat().st_size)
