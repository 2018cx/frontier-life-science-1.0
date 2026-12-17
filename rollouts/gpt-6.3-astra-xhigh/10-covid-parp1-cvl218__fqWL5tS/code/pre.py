from archs import *

with concurrent.futures.ThreadPoolExecutor(6) as p:
    jobs = [
        p.submit(prefetch, a, min(a + 2097152, y))
        for x, y in [(38273200000, 38306400000), (38948000000, 38951800000)]
        for a in range(x // 65536 * 65536, y, 2097152)
    ]
    for j in concurrent.futures.as_completed(jobs):
        print("prefetched", j.result(), flush=True)
