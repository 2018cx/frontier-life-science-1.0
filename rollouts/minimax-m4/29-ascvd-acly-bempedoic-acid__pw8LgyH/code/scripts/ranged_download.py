"""Resumable, parallel HTTP range downloader (robust against stalled connections)."""
import json
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

import netutil
import requests

netutil.install()

CHUNK = 32 * 1024 * 1024
_lock = threading.Lock()


def _size(url):
    for attempt in range(6):
        try:
            r = requests.head(url, timeout=45, headers={"User-Agent": "research-analysis/1.0"},
                              allow_redirects=True)
            if r.status_code in (200, 206) and r.headers.get("content-length"):
                return int(r.headers["content-length"])
        except Exception:
            pass
        netutil.rotate(netutil.urlparse_host(url))
        time.sleep(2)
    raise RuntimeError("cannot get size for " + url)


def download(url, dest, workers=2, chunk=CHUNK, log=None):
    size = _size(url)
    nchunks = (size + chunk - 1) // chunk
    state_path = dest + ".state.json"
    done = set()
    if os.path.exists(state_path) and os.path.exists(dest):
        try:
            done = set(json.load(open(state_path))["done"])
        except Exception:
            done = set()
    if not os.path.exists(dest) or os.path.getsize(dest) != size:
        with open(dest, "wb") as fh:
            fh.truncate(size)
        done = set()
    todo = [i for i in range(nchunks) if i not in done]

    def say(msg):
        if log:
            with _lock:
                with open(log, "a") as fh:
                    fh.write("%s %s\n" % (time.strftime("%H:%M:%S"), msg))
        else:
            print(msg, flush=True)

    say("start %s size=%d chunks=%d todo=%d" % (os.path.basename(dest), size, nchunks, len(todo)))

    def fetch_chunk(i):
        a = i * chunk
        b = min(a + chunk, size) - 1
        for attempt in range(10):
            try:
                r = requests.get(url, headers={"Range": "bytes=%d-%d" % (a, b),
                                               "User-Agent": "research-analysis/1.0"},
                                 timeout=60)
                if r.status_code == 206 and len(r.content) == (b - a + 1):
                    with open(dest, "r+b") as fh:
                        fh.seek(a)
                        fh.write(r.content)
                    with _lock:
                        done.add(i)
                        json.dump({"done": sorted(done), "size": size, "nchunks": nchunks},
                                  open(state_path, "w"))
                    return i, True
            except Exception:
                pass
            netutil.rotate(netutil.urlparse_host(url))
            time.sleep(2 + attempt)
        return i, False

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=workers) as ex:
        for k, (i, ok) in enumerate(ex.map(fetch_chunk, todo)):
            if k % 5 == 0 or not ok:
                say("chunk %d ok=%s (%d/%d) elapsed=%.0fs" % (i, ok, k + 1, len(todo), time.time() - t0))
    missing = [i for i in range(nchunks) if i not in done]
    say("finished %s missing=%d elapsed=%.0fs" % (os.path.basename(dest), len(missing), time.time() - t0))
    return len(missing) == 0


if __name__ == "__main__":
    url, dest = sys.argv[1], sys.argv[2]
    log = sys.argv[3] if len(sys.argv) > 3 else None
    ok = download(url, dest, log=log)
    sys.exit(0 if ok else 1)
