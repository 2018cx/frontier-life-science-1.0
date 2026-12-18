import argparse, concurrent.futures, hashlib, pathlib, requests, sys, time

parser = argparse.ArgumentParser()
parser.add_argument('url')
parser.add_argument('output')
parser.add_argument('--expected-size', type=int, required=True)
parser.add_argument('--chunk-mib', type=int, default=4)
parser.add_argument('--workers', type=int, default=12)
args = parser.parse_args()
size = args.expected_size
chunk_size = args.chunk_mib * 1024 * 1024
ranges = [(start, min(start + chunk_size - 1, size - 1)) for start in range(0, size, chunk_size)]
path = pathlib.Path(args.output)
with path.open('wb') as out:
    out.truncate(size)

def fetch(pair):
    index, bounds = pair
    for attempt in range(8):
        try:
            response = requests.get(args.url, headers={'Range': f'bytes={bounds[0]}-{bounds[1]}'}, timeout=180)
            if response.status_code != 206 or len(response.content) != bounds[1] - bounds[0] + 1:
                raise RuntimeError(f'bad response {response.status_code} {len(response.content)}')
            return index, bounds[0], response.content
        except Exception as error:
            if attempt == 7:
                raise
            print(f'retry {bounds[0]}: {error}', flush=True)
            time.sleep(2 ** attempt)

start = time.time()
done = 0
digest = hashlib.sha256()
with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool, path.open('r+b') as out:
    jobs = [pool.submit(fetch, (index, pair)) for index, pair in enumerate(ranges)]
    for future in concurrent.futures.as_completed(jobs):
        index, offset, data = future.result()
        out.seek(offset)
        out.write(data)
        done += len(data)
        print(f'{done}/{size} ({done / size:.1%}); {time.time() - start:.1f}s', flush=True)
with path.open('rb') as source:
    for block in iter(lambda: source.read(1024 * 1024), b''):
        digest.update(block)
print('size', path.stat().st_size, 'sha256', digest.hexdigest(), flush=True)
