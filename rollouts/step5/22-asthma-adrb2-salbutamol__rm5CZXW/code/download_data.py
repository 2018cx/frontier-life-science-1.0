import hashlib
import json
import time
from pathlib import Path

import requests


ROOT = Path("/app/data")
ROOT.mkdir(parents=True, exist_ok=True)
MANIFEST = ROOT / "download_manifest.jsonl"


def download(url, destination, attempts=6):
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size > 1000:
        return destination
    last_error = None
    for attempt in range(attempts):
        try:
            with requests.get(url, stream=True, timeout=(30, 180)) as response:
                response.raise_for_status()
                temporary = destination.with_suffix(destination.suffix + ".part")
                digest = hashlib.sha256()
                with temporary.open("wb") as handle:
                    for block in response.iter_content(1024 * 1024):
                        handle.write(block)
                        digest.update(block)
                temporary.replace(destination)
            record = {
                "url": url,
                "path": str(destination),
                "bytes": destination.stat().st_size,
                "sha256": digest.hexdigest(),
            }
            with MANIFEST.open("a") as handle:
                handle.write(json.dumps(record) + "\n")
            print(destination.name, record["bytes"], flush=True)
            return destination
        except Exception as error:
            last_error = error
            print(f"retry {attempt + 1}: {url}: {error}", flush=True)
            time.sleep(2 ** attempt)
    raise RuntimeError(f"failed to download {url}: {last_error}")


for structure in ["2RH1", "2Y03", "2Y04", "6H7J", "6H7M", "7DHI", "7DHR"]:
    download(
        f"https://files.rcsb.org/download/{structure}.cif",
        ROOT / "structures" / f"{structure}.cif",
    )

for accession in ["P07550", "P08588"]:
    download(
        f"https://rest.uniprot.org/uniprotkb/{accession}.fasta",
        ROOT / "uniprot" / f"{accession}.fasta",
    )

for accession in ["E-GEOD-38003", "E-GEOD-52778"]:
    download(
        f"https://www.ebi.ac.uk/biostudies/files/{accession}/{accession}.sdrf.txt",
        ROOT / f"{accession}.sdrf.txt",
    )

files = json.loads((ROOT / "E-GEOD-38003_files.json").read_text())
for item in files["items"]:
    if item["path"].endswith("GeneStatus.csv"):
        download(
            f"https://www.ebi.ac.uk/biostudies/files/E-GEOD-38003/{item['path']}",
            ROOT / "GSE38003" / item["path"],
        )

download(
    "https://ftp.ensembl.org/pub/current_fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz",
    ROOT / "Homo_sapiens.GRCh38.cdna.all.fa.gz",
)
