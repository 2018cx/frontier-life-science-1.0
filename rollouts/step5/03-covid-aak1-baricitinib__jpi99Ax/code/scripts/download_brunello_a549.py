import concurrent.futures
import gzip
import hashlib
import json
import os
import pathlib
import time

import requests

META = pathlib.Path('/app/analysis/raw/PRJNA798057_read_run_full.json')
OUT = pathlib.Path('/app/analysis/raw/fastq_brunello_a549')
SELECTED = {
    'SRR17761011': 'A549_ACE2_Cas9KO_infected_construct2',
    'SRR17761014': 'A549_ACE2_Cas9KO_uninfected_construct2',
    'SRR17761012': 'A549_ACE2_Cas9KO_infected_construct1',
    'SRR17761013': 'A549_ACE2_Cas9KO_uninfected_construct1',
}
CHUNK = 4 * 1024 * 1024
WORKERS = 6


def get_range(url, start, end, attempts=10):
    last = None
    for attempt in range(attempts):
        try:
            response = requests.get(url, headers={'Range': f'bytes={start}-{end}'}, timeout=(30, 180), stream=True)
            response.raise_for_status()
            if response.status_code != 206:
                raise RuntimeError(f'expected 206, got {response.status_code}')
            content_range = response.headers.get('Content-Range', '')
            if not content_range.startswith(f'bytes {start}-{end}/'):
                raise RuntimeError(f'unexpected Content-Range {content_range}')
            data = response.content
            if len(data) != end - start + 1:
                raise RuntimeError(f'short range {len(data)} != {end-start+1}')
            return data
        except Exception as exc:
            last = exc
            time.sleep(min(2 ** attempt, 20))
    raise RuntimeError(f'range {start}-{end} failed: {last!r}')


def download(record):
    run = record['run_accession']
    label = SELECTED[run]
    target = OUT / f'{label}.fastq.gz'
    marker_dir = OUT / f'{label}.chunks'
    marker_dir.mkdir(parents=True, exist_ok=True)
    expected = int(record['fastq_bytes'])
    url = 'https://' + record['fastq_ftp']
    fd = os.open(target, os.O_CREAT | os.O_WRONLY, 0o644)
    try:
        os.ftruncate(fd, expected)
    finally:
        os.close(fd)
    ranges = [(start, min(start + CHUNK, expected) - 1) for start in range(0, expected, CHUNK)]
    completed_bytes = 0
    run_started = time.time()

    def transfer(start, end, depth=0):
        nonlocal completed_bytes
        marker = marker_dir / f'{start}-{end}.ok'
        if marker.exists():
            return
        try:
            data = get_range(url, start, end)
        except Exception:
            if end - start + 1 <= 1024 * 1024 or depth >= 4:
                raise
            mid = (start + end) // 2
            transfer(start, mid, depth + 1)
            transfer(mid + 1, end, depth + 1)
            return
        fd = os.open(target, os.O_WRONLY)
        try:
            written = 0
            while written < len(data):
                written += os.pwrite(fd, data[written:], start + written)
        finally:
            os.close(fd)
        marker.write_text(f'{len(data)}\n')
        old_completed = completed_bytes
        completed_bytes += len(data)
        if completed_bytes // (128 * 1024 * 1024) > old_completed // (128 * 1024 * 1024):
            elapsed = time.time() - run_started
            print(label, f'{completed_bytes/expected:.1%}', f'{completed_bytes/1e6:.0f}/{expected/1e6:.0f} MB', f'{completed_bytes/elapsed/1e6:.2f} MB/s', flush=True)

    with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
        list(executor.map(lambda bounds: transfer(*bounds), ranges))
    if target.stat().st_size != expected:
        raise RuntimeError(f'{label}: wrong file size {target.stat().st_size}')
    print(label, 'all chunks complete', round(time.time() - run_started, 1), 's', flush=True)
    return record, label, target


OUT.mkdir(parents=True, exist_ok=True)
records = [record for record in json.loads(META.read_text()) if record['run_accession'] in SELECTED]
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    targets = list(executor.map(download, records))

results = []
for record, label, target in targets:
    with gzip.open(target, 'rb') as handle:
        while handle.read(16 * 1024 * 1024):
            pass
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b''):
            digest.update(chunk)
    result = {
        'run_accession': record['run_accession'],
        'label': label,
        'sample_title': record['sample_title'],
        'url': 'https://' + record['fastq_ftp'],
        'expected_bytes': int(record['fastq_bytes']),
        'observed_bytes': target.stat().st_size,
        'gzip_integrity': True,
        'sha256': digest.hexdigest(),
        'read_count_metadata': int(record.get('read_count') or 0),
    }
    (OUT / f'{label}.sha256.json').write_text(json.dumps(result, indent=2) + '\n')
    results.append(result)
    print(label, 'gzip integrity OK', result['sha256'], flush=True)
(OUT / 'download_manifest.json').write_text(json.dumps(results, indent=2) + '\n')
print('DONE', flush=True)
