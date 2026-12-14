import concurrent.futures, hashlib, json, os, pathlib, threading, time
import requests

META = pathlib.Path('/app/analysis/raw/PRJNA664769_read_run.json')
OUT = pathlib.Path('/app/analysis/raw/fastq')
OUT.mkdir(parents=True, exist_ok=True)
records = json.loads(META.read_text())
CHUNK = 16 * 1024 * 1024
WORKERS = 8
progress_lock = threading.Lock()
started_all = time.time()

def get_range(url, start, end, attempts=8):
    last = None
    for attempt in range(attempts):
        try:
            response = requests.get(url, headers={'Range': f'bytes={start}-{end}'}, timeout=(60, 300), stream=True)
            response.raise_for_status()
            if response.status_code != 206:
                raise RuntimeError(f'expected 206, got {response.status_code}')
            expected_range = f'bytes {start}-{end}/'
            if not response.headers.get('Content-Range', '').startswith(expected_range):
                raise RuntimeError(f'unexpected Content-Range {response.headers.get("Content-Range")}')
            data = response.content
            if len(data) != end - start + 1:
                raise RuntimeError(f'short range {len(data)} != {end-start+1}')
            return data
        except Exception as exc:
            last = exc
            time.sleep(min(2 ** attempt, 30))
    raise RuntimeError(f'range {start}-{end} failed: {last!r}')

def download(record):
    run = record['run_accession']
    target = OUT / (run + '.fastq.gz')
    expected = int(record['fastq_bytes'])
    url = 'https://' + record['fastq_ftp']
    ranges = [(start, min(start + CHUNK, expected) - 1) for start in range(0, expected, CHUNK)]
    if target.exists() and target.stat().st_size == expected:
        print(run, 'already complete', flush=True)
    else:
        with target.open('wb') as handle:
            handle.truncate(expected)
        completed = 0
        lock = threading.Lock()
        run_started = time.time()
        def transfer(bounds):
            nonlocal completed
            start, end = bounds
            data = get_range(url, start, end)
            fd = os.open(target, os.O_WRONLY)
            try:
                os.pwrite(fd, data, start)
            finally:
                os.close(fd)
            with lock:
                completed += len(data)
                if completed // (256 * 1024 * 1024) > (completed - len(data)) // (256 * 1024 * 1024):
                    elapsed = time.time() - run_started
                    print(run, f'{completed/expected:.1%}', f'{completed/1e6:.0f}/{expected/1e6:.0f} MB', f'{completed/elapsed/1e6:.2f} MB/s', flush=True)
        with concurrent.futures.ThreadPoolExecutor(max_workers=WORKERS) as executor:
            list(executor.map(transfer, ranges))
        if target.stat().st_size != expected:
            raise RuntimeError(f'{run}: wrong file size {target.stat().st_size}')
        print(run, 'download complete', round(time.time()-run_started, 1), 's', flush=True)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b''):
            digest.update(chunk)
    result = {
        'run_accession': run,
        'sample_title': record['sample_title'],
        'url': url,
        'expected_bytes': expected,
        'observed_bytes': target.stat().st_size,
        'sha256': digest.hexdigest(),
        'read_count_metadata': int(record['read_count']),
    }
    (OUT / (run + '.sha256.json')).write_text(json.dumps(result, indent=2) + '\n')
    print(run, 'sha256', result['sha256'], flush=True)
    return result

with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    results = list(executor.map(download, records))
(OUT / 'download_manifest.json').write_text(json.dumps(results, indent=2) + '\n')
print('total elapsed', round(time.time()-started_all, 1), 's', flush=True)
