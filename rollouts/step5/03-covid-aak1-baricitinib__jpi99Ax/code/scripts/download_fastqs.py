import concurrent.futures, hashlib, json, pathlib, time
import requests

META = pathlib.Path('/app/analysis/raw/PRJNA664769_read_run.json')
OUT = pathlib.Path('/app/analysis/raw/fastq')
OUT.mkdir(parents=True, exist_ok=True)
records = json.loads(META.read_text())

def download(record):
    run = record['run_accession']
    target = OUT / (run + '.fastq.gz')
    expected = int(record['fastq_bytes'])
    if target.exists() and target.stat().st_size == expected:
        print(run, 'already present', flush=True)
    else:
        url = 'https://' + record['fastq_ftp']
        print(run, 'downloading', expected, url, flush=True)
        started = time.time()
        with requests.get(url, stream=True, timeout=(60, 300)) as response:
            response.raise_for_status()
            with target.open('wb') as handle:
                for chunk in response.iter_content(8 * 1024 * 1024):
                    if chunk:
                        handle.write(chunk)
        print(run, 'downloaded', target.stat().st_size, 'in', round(time.time()-started, 1), 's', flush=True)
    digest = hashlib.sha256()
    with target.open('rb') as handle:
        for chunk in iter(lambda: handle.read(16 * 1024 * 1024), b''):
            digest.update(chunk)
    result = {
        'run_accession': run,
        'sample_title': record['sample_title'],
        'url': 'https://' + record['fastq_ftp'],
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
print(json.dumps(results, indent=2), flush=True)
