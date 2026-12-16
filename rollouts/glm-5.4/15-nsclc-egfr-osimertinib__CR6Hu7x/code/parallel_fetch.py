"""Parallel byte-range downloader (figshare answers Range requests with 206).
Usage: parallel_fetch.py URL OUT NCHUNKS"""
import sys, os, urllib.request, threading

url, out, n = sys.argv[1], sys.argv[2], int(sys.argv[3])
r = urllib.request.urlopen(urllib.request.Request(url, method="HEAD"))
final = r.geturl()
size = int(r.headers["Content-Length"])
if os.path.exists(out) and os.path.getsize(out) == size:
    print("exists", size)
    sys.exit()
step = size // n + 1
with open(out + ".part", "wb") as f:
    f.truncate(size)


def get(i):
    a = i * step
    b = min(size - 1, a + step - 1)
    for attempt in range(6):
        try:
            rq = urllib.request.Request(final, headers={"Range": f"bytes={a}-{b}"})
            data = urllib.request.urlopen(rq, timeout=600).read()
            if len(data) == b - a + 1:
                with open(out + ".part", "r+b") as f:
                    f.seek(a)
                    f.write(data)
                print("chunk", i, "done", flush=True)
                return
        except Exception as e:  # retry the chunk
            print("chunk", i, "retry", attempt, e, flush=True)


ths = [threading.Thread(target=get, args=(i,)) for i in range(n)]
[t.start() for t in ths]
[t.join() for t in ths]
os.rename(out + ".part", out)
print("done", size)
