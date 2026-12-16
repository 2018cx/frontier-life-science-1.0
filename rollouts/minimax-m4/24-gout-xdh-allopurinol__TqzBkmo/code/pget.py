"""Parallel range downloader with per-chunk retry/resume (links here are slow and flaky)."""
import sys, os, time, threading
sys.path.insert(0, '/app/analysis')
import net, requests

def head_size(url):
    r = requests.head(url, timeout=(10, 60), allow_redirects=True)
    if r.status_code >= 400:
        r = requests.get(url, headers={'Range': 'bytes=0-0'}, timeout=(10, 60))
    return int(r.headers.get('Content-Length') or r.headers['Content-Range'].split('/')[-1]), \
           r.headers.get('Accept-Ranges', '')

def worker(url, path, jobs, lock, state, threads=8, chunk=4 << 20):
    s = requests.Session()
    while True:
        with lock:
            if not jobs:
                return
            i, (b, e) = jobs.pop(0)
            state['inflight'].add(i)
        for attempt in range(8):
            try:
                r = s.get(url, headers={'Range': 'bytes=%d-%d' % (b, e)}, timeout=(15, 120))
                if r.status_code not in (200, 206):
                    raise RuntimeError('status %d' % r.status_code)
                data = r.content
                if len(data) != e - b + 1:
                    raise RuntimeError('short read %d != %d' % (len(data), e - b + 1))
                with lock:
                    with open(path, 'r+b') as f:
                        f.seek(b); f.write(data)
                    state['done'] += len(data)
                    state['done_idx'].add(i)
                    with open(path + '.parts', 'a') as pf:
                        pf.write('%d\n' % i)
                break
            except Exception as ex:
                if attempt == 7:
                    with lock:
                        state['failed'].append((i, str(ex)))
                    return
                time.sleep(1.5 * (attempt + 1))

def download(url, path, nthreads=8, chunk=4 << 20):
    size, ranges = head_size(url)
    print('size %.1f MB, accept-ranges=%s' % (size / 1e6, ranges), flush=True)
    if os.path.exists(path) and os.path.getsize(path) == size:
        print('already complete', flush=True); return size
    with open(path, 'wb') as f:
        f.truncate(size)
    jobs = []
    b = 0; i = 0
    while b < size:
        e = min(b + chunk - 1, size - 1)
        jobs.append((i, (b, e))); b = e + 1; i += 1
    done_idx = set()
    parts = path + '.parts'
    if os.path.exists(parts):
        done_idx = {int(x) for x in open(parts).read().split()}
        print('resuming: %d chunks already done' % len(done_idx), flush=True)
        jobs = [j for j in jobs if j[0] not in done_idx]
    lock = threading.Lock()
    state = {'done': 0, 'failed': [], 'inflight': set(), 'done_idx': done_idx}
    t0 = time.time()
    state['done'] = len(done_idx) * chunk
    ths = [threading.Thread(target=worker, args=(url, path, jobs, lock, state, nthreads, chunk)) for _ in range(nthreads)]
    [t.start() for t in ths]
    while any(t.is_alive() for t in ths):
        time.sleep(10)
        d = state['done']; el = time.time() - t0
        print('  %6.1f/%6.1f MB  %.2f MB/s  eta %.0fs' % (d / 1e6, size / 1e6, d / 1e6 / max(el, 1), (size - d) / max(d / max(el, 1), 1)), flush=True)
    [t.join() for t in ths]
    print('done in %.0fs, failed chunks: %s' % (time.time() - t0, state['failed']), flush=True)
    return size

if __name__ == '__main__':
    download(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 8)
