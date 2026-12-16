"""Extract a genomic window (GRCh38) from a GWAS Catalog harmonised file.
usage: extract_window.py <in.tsv.gz> <chrom> <start> <end> <out.tsv>"""
import gzip
import sys

inp, chrom, start, end, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
n = kept = 0
with gzip.open(inp, "rt", encoding="utf-8", errors="replace") as fh, open(out, "w") as fo:
    header = fh.readline()
    fo.write(header)
    cols = header.rstrip("\n").split("\t")
    idx = {c: i for i, c in enumerate(cols)}
    ic = idx.get("hm_chrom", idx.get("chromosome"))
    ip = idx.get("hm_pos", idx.get("base_pair_location"))
    for line in fh:
        n += 1
        f = line.rstrip("\n").split("\t")
        try:
            c = f[ic].replace("chr", "")
            p = int(f[ip])
        except (ValueError, IndexError):
            continue
        if c == chrom and start <= p <= end:
            fo.write(line)
            kept += 1
print("%s rows=%d kept=%d" % (out, n, kept))
