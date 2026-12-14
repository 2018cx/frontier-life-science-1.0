#!/usr/bin/env python3
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


ROOT = Path("/app/data")
ROOT.mkdir(parents=True, exist_ok=True)
SESSION = requests.Session()
SESSION.mount("https://", HTTPAdapter(max_retries=Retry(total=8, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])))

URLS = {
    "gwas_GCST90000016_GRCh37.tsv": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90000001-GCST90001000/GCST90000016/GCST90000016_buildGRCh37.tsv",
    "gwas_GCST90077745_GRCh38.tsv.gz": "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90077001-GCST90078000/GCST90077745/GCST90077745_buildGRCh38.tsv.gz",
    "finngen_R12_manifest.tsv": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_manifest.tsv",
    "finngen_R12_summary_stats_readme.txt": "https://storage.googleapis.com/finngen-public-data-r12/summary_stats/finngen_R12_summary_stats_readme.txt",
    "GCST90000016_metadata.json": "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90000016",
    "GCST90077745_metadata.json": "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90077745",
    "gene_CALCA.json": "https://rest.ensembl.org/lookup/symbol/homo_sapiens/CALCA?content-type=application/json",
    "gene_CALCRL.json": "https://rest.ensembl.org/lookup/symbol/homo_sapiens/CALCRL?content-type=application/json",
    "gene_RAMP1.json": "https://rest.ensembl.org/lookup/symbol/homo_sapiens/RAMP1?content-type=application/json",
}

for pdb_id in ["6UMG", "6UMH", "6UMI", "6UMJ", "7KNT", "7KNU", "3N7P", "3N7R", "3N7S"]:
    URLS[f"pdb_{pdb_id}.cif"] = f"https://files.rcsb.org/download/{pdb_id}.cif"
    URLS[f"pdb_{pdb_id}_entry.json"] = f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def download_large(url, path):
    response = SESSION.get(url, headers={"Range": "bytes=0-0"}, timeout=(30, 120))
    response.raise_for_status()
    content_range = response.headers.get("Content-Range")
    if not content_range:
        raise RuntimeError(f"Server did not honor range request for {url}")
    total = int(content_range.split("/")[-1])
    chunk_size = 16 * 1024 * 1024
    ranges = [(start, min(start + chunk_size, total) - 1) for start in range(0, total, chunk_size)]

    def fetch_range(item):
        index, (start, end) = item
        part = path.with_name(path.name + f".part{index:03d}")
        if part.exists() and part.stat().st_size == end - start + 1:
            return index, part
        with SESSION.get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(30, 300)) as part_response:
            part_response.raise_for_status()
            expected = end - start + 1
            if len(part_response.content) != expected:
                raise RuntimeError(f"Range {index} for {url}: expected {expected}, got {len(part_response.content)}")
            part.write_bytes(part_response.content)
        return index, part

    print(f"parallel range download {filename}: {total} bytes in {len(ranges)} chunks", flush=True)
    with ThreadPoolExecutor(max_workers=12) as pool:
        futures = [pool.submit(fetch_range, item) for item in enumerate(ranges)]
        for future in as_completed(futures):
            future.result()
    with path.open("wb") as output:
        for index in range(len(ranges)):
            part = path.with_name(path.name + f".part{index:03d}")
            with part.open("rb") as handle:
                for block in iter(lambda: handle.read(1024 * 1024), b""):
                    output.write(block)
            part.unlink()
    if path.stat().st_size != total:
        raise RuntimeError(f"Assembled size mismatch for {path}")


manifest = {}
for filename, url in URLS.items():
    path = ROOT / filename
    if not path.exists() or path.stat().st_size == 0:
        started = time.time()
        if filename.startswith("gwas_GCST90000016"):
            download_large(url, path)
        else:
            partial = path.with_suffix(path.suffix + ".part")
            with SESSION.get(url, stream=True, timeout=(30, 300)) as response:
                response.raise_for_status()
                with partial.open("wb") as handle:
                    for block in response.iter_content(8 * 1024 * 1024):
                        if block:
                            handle.write(block)
            partial.replace(path)
        print(f"downloaded {filename}: {path.stat().st_size} bytes in {time.time()-started:.1f}s", flush=True)
    manifest[filename] = {
        "url": url,
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
    }
    print(f"ready {filename}: {path.stat().st_size} bytes sha256={manifest[filename]['sha256']}", flush=True)

with (ROOT / "download_manifest.json").open("w") as handle:
    json.dump(manifest, handle, indent=2, sort_keys=True)
