#!/usr/bin/env python3
"""Fetch raw GWAS rows around CGRP-pathway genes from harmonized files.

GWAS Catalog is used only as a file index.  The numerical evidence is read
from the indexed summary-statistics files themselves.
"""
import csv
import gzip
import os
import time

import pysam

import doh

OUT = "/app/analysis/loci"
os.makedirs(OUT, exist_ok=True)

HOST = "ftp.ebi.ac.uk"
IP = doh._doh(HOST)[0]
HEADERS = {"Host": HOST, "User-Agent": "CGRP-reanalysis/1.0"}

DATASETS = {
    "GCST90000016": {
        "url": f"http://{IP}/pub/databases/gwas/summary_statistics/"
        "GCST90000001-GCST90001000/GCST90000016/harmonised/"
        "GCST90000016.h.tsv.gz",
        "index": "/app/analysis/GCST90000016.h.tsv.gz.tbi",
        "kind": "OR_noSE",
    },
    "GCST90671940": {
        "url": f"http://{IP}/pub/databases/gwas/summary_statistics/"
        "GCST90671001-GCST90672000/GCST90671940/harmonised/"
        "GCST90671940.h.tsv.gz",
        "index": "/app/analysis/GCST90671940.h.tsv.gz.tbi",
        "kind": "beta_SE",
    },
    "GCST90475837": {
        "url": f"http://{IP}/pub/databases/gwas/summary_statistics/"
        "GCST90475001-GCST90476000/GCST90475837/harmonised/"
        "GCST90475837.h.tsv.gz",
        "index": "/app/analysis/GCST90475837.h.tsv.gz.tbi",
        "kind": "OR_CI",
    },
}

# GRCh38 coordinates from Ensembl lookup (saved in ensembl_*.json).
GENES = {
    "CALCA": ("11", 14966622, 14972357),
    "CALCRL": ("2", 187341946, 187448506),
    "RAMP1": ("2", 237858893, 237923438),
}
FLANK = 1_000_000


def open_tabix(config):
    last = None
    for attempt in range(12):
        try:
            return pysam.TabixFile(config["url"], index=config["index"])
        except Exception as exc:  # remote server occasionally resets connections
            last = exc
            print("open retry", attempt, repr(exc), flush=True)
            time.sleep(2 + attempt)
    raise last


def fetch_rows(tbx, chrom, start, end):
    last = None
    for attempt in range(12):
        try:
            return list(tbx.fetch(chrom, start - 1, end))
        except Exception as exc:
            last = exc
            print("fetch retry", attempt, repr(exc), flush=True)
            time.sleep(2 + attempt)
    raise last


for accession, config in DATASETS.items():
    tbx = open_tabix(config)
    for gene, (chrom, gene_start, gene_end) in GENES.items():
        start = max(1, gene_start - FLANK)
        end = gene_end + FLANK
        rows = fetch_rows(tbx, chrom, start, end)
        path = f"{OUT}/{accession}.{gene}.{chrom}_{start}_{end}.raw.tsv.gz"
        with gzip.open(path, "wt") as handle:
            for row in rows:
                handle.write(row + "\n")
        print(accession, gene, chrom, start, end, len(rows), path, flush=True)
    tbx.close()
