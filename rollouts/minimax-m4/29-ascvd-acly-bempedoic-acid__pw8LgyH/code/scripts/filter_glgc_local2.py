"""Same filter for the GLGC EUR LDL-C file that excludes UK Biobank."""
import gzip
import time

IN = "/app/analysis/data/glgc_ldl_eur_noukb.gz"
OUT_LOCUS = "/app/analysis/data/glgc_ldl_noukb_acly_locus.tsv"
OUT_SIG = "/app/analysis/data/glgc_ldl_noukb_gwsig.tsv"
LO, HI = 39_000_000, 41_200_000
PTHRESH = 5e-8

t0 = time.time()
n = n_locus = n_sig = 0
with gzip.open(IN, "rt", encoding="utf-8", errors="replace") as fh, \
        open(OUT_LOCUS, "w") as fo_locus, open(OUT_SIG, "w") as fo_sig:
    header = fh.readline()
    cols = header.rstrip("\n").split("\t")
    idx = {c: i for i, c in enumerate(cols)}
    i_chr, i_pos, i_p = idx["CHROM"], idx["POS_b37"], idx["pvalue"]
    fo_locus.write(header)
    fo_sig.write(header)
    for line in fh:
        n += 1
        if n % 5_000_000 == 0:
            print("rows=%d locus=%d sig=%d elapsed=%.0fs" % (n, n_locus, n_sig, time.time() - t0), flush=True)
        f = line.rstrip("\n").split("\t")
        try:
            chrom = f[i_chr]
            pos = int(f[i_pos])
            p = float(f[i_p])
        except (ValueError, IndexError):
            continue
        if chrom in ("17", "chr17") and LO <= pos <= HI:
            fo_locus.write(line)
            n_locus += 1
        elif p < PTHRESH:
            fo_sig.write(line)
            n_sig += 1
print("DONE rows=%d locus=%d sig=%d elapsed=%.0fs" % (n, n_locus, n_sig, time.time() - t0), flush=True)
