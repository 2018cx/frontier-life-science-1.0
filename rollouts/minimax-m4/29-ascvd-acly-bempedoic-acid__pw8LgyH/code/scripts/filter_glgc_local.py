"""Filter the locally downloaded GLGC-2021 EUR LDL-C file."""
import gzip
import time

IN = "/app/analysis/data/glgc_ldl_eur.gz"
OUT_LOCUS = "/app/analysis/data/glgc_ldl_acly_locus.tsv"
OUT_SIG = "/app/analysis/data/glgc_ldl_gwsig.tsv"
OUT_BG = "/app/analysis/data/glgc_ldl_background.tsv"
LO, HI = 39_000_000, 41_200_000
PTHRESH = 5e-8

t0 = time.time()
n = n_locus = n_sig = n_bg = 0
with gzip.open(IN, "rt", encoding="utf-8", errors="replace") as fh, \
        open(OUT_LOCUS, "w") as fo_locus, \
        open(OUT_SIG, "w") as fo_sig, \
        open(OUT_BG, "w") as fo_bg:
    header = fh.readline()
    cols = header.rstrip("\n").split("\t")
    idx = {c: i for i, c in enumerate(cols)}
    i_chr, i_pos, i_p = idx["CHROM"], idx["POS_b37"], idx["pvalue"]
    for f in (fo_locus, fo_sig, fo_bg):
        f.write(header)
    for line in fh:
        n += 1
        if n % 5_000_000 == 0:
            print("rows=%d locus=%d sig=%d bg=%d elapsed=%.0fs" % (n, n_locus, n_sig, n_bg, time.time() - t0), flush=True)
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
print("DONE rows=%d locus=%d sig=%d bg=%d elapsed=%.0fs" % (n, n_locus, n_sig, n_bg, time.time() - t0), flush=True)
