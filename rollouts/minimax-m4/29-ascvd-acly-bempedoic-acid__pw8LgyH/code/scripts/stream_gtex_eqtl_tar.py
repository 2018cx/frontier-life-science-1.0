"""Stream the GTEx v8 European cis-eQTL tar archive and extract only the
Liver / Artery / Muscle / Whole-Blood / Adipose / Kidney files, filtering the
*.allpairs.txt.gz members on the fly to rows for ACLY (ENSG00000131473) and
its neighbours, and saving the egenes + signif-pairs files verbatim.
"""
import gzip
import io
import os
import sys
import tarfile
import time

import netutil

netutil.install()

URL = ("https://storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/"
       "GTEx_Analysis_v8_eQTL_EUR.tar")
OUTDIR = "/app/analysis/data/gtex_eqtl"
os.makedirs(OUTDIR, exist_ok=True)
LOG = "/app/analysis/out/stream_gtex_eqtl.log"
GENES = {"ENSG00000131473"}  # ACLY
TISSUES = ("Liver", "Artery_Coronary", "Artery_Aorta", "Muscle_Skeletal",
           "Whole_Blood", "Adipose_Subcutaneous", "Kidney_Cortex")

log = open(LOG, "w")


def say(*a):
    m = " ".join(str(x) for x in a)
    print(m, flush=True)
    log.write(m + "\n")
    log.flush()


t0 = time.time()
resp = netutil.robust_stream(URL, timeout=180)
say("opened", resp.status_code, resp.headers.get("content-length"))
tf = tarfile.open(fileobj=resp.raw, mode="r|")
n_allpairs = 0
for member in tf:
    name = member.name
    base = os.path.basename(name)
    if not base:
        continue
    tissue = base.split(".")[0]
    if tissue not in TISSUES:
        continue
    if member.isdir():
        continue
    fobj = tf.extractfile(member)
    if fobj is None:
        continue
    if "allpairs" in base:
        # filter rows for ACLY gene
        out = os.path.join(OUTDIR, tissue + ".allpairs.ACLY.tsv")
        gz = gzip.GzipFile(fileobj=fobj)
        text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
        header = text.readline()
        with open(out, "w") as fh:
            fh.write(header)
            kept = 0
            for line in text:
                if any(g in line for g in GENES):
                    fh.write(line)
                    kept += 1
        say("member", base, "-> kept", kept, "rows; elapsed %.0fs" % (time.time() - t0))
        n_allpairs += 1
    else:
        out = os.path.join(OUTDIR, base)
        with open(out, "wb") as fh:
            while True:
                chunk = fobj.read(1 << 20)
                if not chunk:
                    break
                fh.write(chunk)
        say("member", base, "saved", os.path.getsize(out), "bytes; elapsed %.0fs" % (time.time() - t0))
say("DONE allpairs members:", n_allpairs, "elapsed %.0fs" % (time.time() - t0))
