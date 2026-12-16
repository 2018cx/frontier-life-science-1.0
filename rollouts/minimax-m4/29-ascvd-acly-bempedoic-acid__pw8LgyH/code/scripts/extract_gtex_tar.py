"""Extract the tissue files of interest from the GTEx v8 EUR cis-eQTL tar and
filter the all-pairs files down to ACLY (+ neighbouring genes for context)."""
import gzip
import io
import os
import tarfile
import time

TAR = "/app/analysis/data/gtex_eqtl_eur.tar"
OUTDIR = "/app/analysis/data/gtex_eqtl"
os.makedirs(OUTDIR, exist_ok=True)
TISSUES = ("Liver", "Artery_Coronary", "Artery_Aorta", "Muscle_Skeletal",
           "Whole_Blood", "Adipose_Subcutaneous", "Kidney_Cortex")
GENES = ("ENSG00000131473",)  # ACLY

t0 = time.time()
tf = tarfile.open(TAR)
members = tf.getmembers()
print("tar members:", len(members), flush=True)
names = [m.name for m in members]
print("first 5:", names[:5], flush=True)
for m in members:
    base = os.path.basename(m.name)
    if not base:
        continue
    tissue = base.split(".")[0]
    if tissue not in TISSUES or m.isdir():
        continue
    if "allpairs" in base:
        fobj = tf.extractfile(m)
        gz = gzip.GzipFile(fileobj=fobj)
        text = io.TextIOWrapper(gz, encoding="utf-8", errors="replace")
        header = text.readline()
        out = os.path.join(OUTDIR, tissue + ".allpairs.ACLY.tsv")
        kept = 0
        with open(out, "w") as fh:
            fh.write(header)
            for line in text:
                if any(g in line for g in GENES):
                    fh.write(line)
                    kept += 1
        print("allpairs", base, "kept", kept, "elapsed %.0fs" % (time.time() - t0), flush=True)
    else:
        out = os.path.join(OUTDIR, base)
        if os.path.exists(out) and os.path.getsize(out) == m.size:
            continue
        fobj = tf.extractfile(m)
        with open(out, "wb") as fh:
            while True:
                chunk = fobj.read(1 << 20)
                if not chunk:
                    break
                fh.write(chunk)
        print("saved", base, m.size, "elapsed %.0fs" % (time.time() - t0), flush=True)
print("DONE elapsed %.0fs" % (time.time() - t0), flush=True)
