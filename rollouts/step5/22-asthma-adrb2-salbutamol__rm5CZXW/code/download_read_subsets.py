import concurrent.futures
import gzip
import hashlib
import json
import re
import time
import zlib
from pathlib import Path

import pandas as pd
import requests


DATA = Path("/app/data")
OUT = Path("/app/analysis/read_subsets")
OUT.mkdir(parents=True, exist_ok=True)
N_PAIRS = 500000
RANGE_BYTES = 80 * 1024 * 1024

sdrf = pd.read_csv(DATA / "E-GEOD-52778.sdrf.txt", sep="\t")
samples = []
for (run, cell_line, treatment), group in sdrf.groupby(["Comment [ENA_RUN]", "Characteristics [cell line]", "FactorValue [treatment]"]):
    mates = {}
    for _, row in group.iterrows():
        uri = row["Comment [FASTQ_URI]"]
        mate = 1 if uri.endswith("_1.fastq.gz") else 2
        mates[mate] = uri.replace("ftp://", "https://")
    samples.append({"run": run, "cell_line": cell_line, "treatment": treatment, "mates": mates})


def fetch_subset(url, destination, pairs, range_bytes):
    if destination.exists() and destination.stat().st_size > 1000:
        with gzip.open(destination, "rt") as handle:
            existing = sum(1 for _ in handle) // 4
        if existing >= pairs:
            return {"url": url, "path": str(destination), "records": existing, "bytes": destination.stat().st_size, "sha256": hashlib.sha256(destination.read_bytes()).hexdigest()}
    last_error = None
    for attempt in range(7):
        try:
            response = requests.get(url, headers={"Range": f"bytes=0-{range_bytes - 1}"}, stream=True, timeout=(30, 180))
            if response.status_code not in (200, 206):
                response.raise_for_status()
            decompressor = zlib.decompressobj(16 + zlib.MAX_WBITS)
            buffer = b""
            record_lines = []
            records = 0
            digest = hashlib.sha256()
            with destination.with_suffix(".fastq.gz.part").open("wb") as raw_handle:
                with gzip.GzipFile(fileobj=raw_handle, mode="wb", mtime=0) as handle:
                    for block in response.iter_content(1024 * 1024):
                        buffer += decompressor.decompress(block)
                        lines = buffer.split(b"\n")
                        buffer = lines.pop()
                        for line in lines:
                            record_lines.append(line + b"\n")
                            if len(record_lines) == 4:
                                payload = b"".join(record_lines)
                                handle.write(payload)
                                digest.update(payload)
                                records += 1
                                record_lines = []
                                if records >= pairs:
                                    break
                        if records >= pairs:
                            break
            response.close()
            if records < pairs:
                raise RuntimeError(f"only recovered {records} records from {url}")
            destination.with_suffix(".fastq.gz.part").replace(destination)
            return {
                "url": url,
                "range_bytes": range_bytes,
                "path": str(destination),
                "records": records,
                "bytes": destination.stat().st_size,
                "sha256": digest.hexdigest(),
            }
        except Exception as error:
            last_error = error
            print(f"retry {attempt + 1}: {destination.name}: {error}", flush=True)
            time.sleep(2 ** attempt)
    raise RuntimeError(f"failed {url}: {last_error}")


jobs = []
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as executor:
    futures = []
    for sample in samples:
        for mate, url in sample["mates"].items():
            destination = OUT / f"{sample['run']}_{mate}.fastq.gz"
            futures.append((sample["run"], mate, executor.submit(fetch_subset, url, destination, N_PAIRS, RANGE_BYTES)))
    for run, mate, future in futures:
        result = future.result()
        result.update({"run": run, "mate": mate})
        jobs.append(result)
        print(run, mate, result["records"], result["bytes"], flush=True)
(OUT / "download_manifest.json").write_text(json.dumps(jobs, indent=2))
print("completed", len(jobs), "mate files")
