#!/usr/bin/env python3
"""Download the primary files used by the analyses; existing files are reused."""

from pathlib import Path

import requests

DATA = Path("/app/analysis/data")
FILES = {
    DATA / "clinvar_variant_summary.txt.gz": "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz",
    DATA / "uniprot_P12883.json": "https://rest.uniprot.org/uniprotkb/P12883.json",
    DATA / "gnomad_v4.1_constraint_metrics.tsv": "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv",
    DATA / "geo/GSE326720_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326720/suppl/GSE326720_ALL.GRCm38_99.rsem.genes.results.csv.gz",
    DATA / "geo/GSE326720_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326720/matrix/GSE326720_series_matrix.txt.gz",
    DATA / "geo/GSE332763_counts.csv.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE332nnn/GSE332763/suppl/GSE332763_Raw_Counts_table.csv.gz",
    DATA / "geo/GSE332763_series_matrix.txt.gz": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE332nnn/GSE332763/matrix/GSE332763_series_matrix.txt.gz",
    DATA / "geo/Mus_musculus.gene_info.gz": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Mus_musculus.gene_info.gz",
    DATA / "patent_US9585883.html": "https://patents.google.com/patent/US9585883B2/en",
}
for entry in ["8QYP", "8QYQ", "8QYR", "9GZ1", "9GZ2", "9YP9", "9YR7"]:
    FILES[DATA / "rcsb" / f"{entry}.cif.gz"] = (
        f"https://files.rcsb.org/download/{entry}.cif.gz"
    )

for path, url in FILES.items():
    if path.exists() and path.stat().st_size:
        print(f"reuse {path}")
        continue
    path.parent.mkdir(parents=True, exist_ok=True)
    print(f"download {url}")
    temp = path.with_suffix(path.suffix + ".part")
    with requests.get(url, stream=True, timeout=60) as response:
        response.raise_for_status()
        with temp.open("wb") as fh:
            for chunk in response.iter_content(chunk_size=1024 * 1024):
                if chunk:
                    fh.write(chunk)
    temp.replace(path)
