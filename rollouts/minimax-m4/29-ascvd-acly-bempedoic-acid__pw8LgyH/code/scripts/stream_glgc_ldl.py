"""Stream the GLGC-2021 European LDL-C summary statistics (bgzip, 2.3 GB) and keep
 (a) every row in the ACLY locus window (chr17:39.0-41.2 Mb, build 37)
 (b) every genome-wide significant row (p < 5e-8)
 (c) a random 1-in-200 sample of the remaining rows (for background calibration)
No local copy of the full file is written.
"""
import gzip
import io
import json
import sys
import time

import netutil

netutil.install()

URL = ("https://csg.sph.umich.edu/willer/public/glgc-lipids2021/results/"
       "ancestry_specific/LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz")
OUT_LOCUS = "/app/analysis/data/glgc_ldl_acly_locus.tsv"
OUT_SIG = "/app/analysis/data/glgc_ldl_gwsig.tsv"
OUT_BG = "/app/analysis/data/glgc_ldl_background.tsv"
LOG = "/app/analysis/out/stream_glgc_ldl.log"

LO = 39_000_000
HI = 41_200_000
PTHRESH = 5e-8

log = open(LOG, "w")


def say(*a):
    msg = " ".join(str(x) for x in a)
    print(msg, flush=True)
    log.write(msg + "\n")
    log.flush()


t0 = time.time()
resp = netutil.robust_stream(URL, timeout=180)
say("stream opened", resp.status_code, resp.headers.get("content-length"))
gz = gzip.GzipFile(fileobj=resp.raw)
text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")

header = text.readline().rstrip("\n")
cols = header.split("\t")
say("header:", cols)
idx = {c: i for i, c in enumerate(cols)}
i_chr = idx["CHROM"]
i_pos = idx["POS_b37"]
i_p = idx["pvalue"]

fo_locus = open(OUT_LOCUS, "w")
fo_sig = open(OUT_SIG, "w")
fo_bg = open(OUT_BG, "w")
for f in (fo_locus, fo_sig, fo_bg):
    f.write(header + "\n")

n = 0
n_locus = 0
n_sig = 0
n_bg = 0
last = time.time()
for line in text:
    n += 1
    if n % 2_000_000 == 0:
        say("rows=%d locus=%d sig=%d bg=%d elapsed=%.0fs" % (n, n_locus, n_sig, n_bg, time.time() - t0))
    fields = line.rstrip("\n").split("\t")
    try:
        chrom = fields[i_chr]
        pos = int(fields[i_pos])
        p = float(fields[i_p])
    except (ValueError, IndexError):
        continue
    if chrom in ("17", "chr17") and LO <= pos <= HI:
        fo_locus.write(line)
        n_locus += 1
    elif p < PTHRESH:
        fo_sig.write(line)
        n_sig += 1
    elif n % 200 == 0:
        fo_bg.write(line)
        n_bg += 1

for f in (fo_locus, fo_sig, fo_bg):
    f.close()
say("DONE rows=%d locus=%d sig=%d bg=%d elapsed=%.0fs" % (n, n_locus, n_sig, n_bg, time.time() - t0))
