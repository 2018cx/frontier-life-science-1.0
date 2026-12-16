"""Run a list of (url, dest) downloads sequentially with the ranged downloader."""
import sys
import time

import ranged_download as rd

jobs = []
for line in open(sys.argv[1]):
    line = line.strip()
    if not line or line.startswith("#"):
        continue
    url, dest = line.split("\t")
    jobs.append((url, dest))

log = sys.argv[2] if len(sys.argv) > 2 else None
for url, dest in jobs:
    ok = rd.download(url, dest, workers=2, log=log)
    if log:
        with open(log, "a") as fh:
            fh.write("%s RESULT %s ok=%s\n" % (time.strftime("%H:%M:%S"), dest, ok))
