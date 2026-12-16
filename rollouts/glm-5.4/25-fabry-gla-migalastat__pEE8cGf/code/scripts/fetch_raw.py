#!/usr/bin/env python3
"""Download public primary data, retaining raw responses and a URL manifest."""
import concurrent.futures
import datetime
import hashlib
import json
import os
from pathlib import Path
import time

import requests

ROOT = Path("/app/data/raw")
ROOT.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "uniprot_GLA.json": "https://rest.uniprot.org/uniprotkb/P06280.json",
    "uniprot_GLA.txt": "https://rest.uniprot.org/uniprotkb/P06280.txt",
    "pubchem_migalastat_properties.json": (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/"
        "property/CanonicalSMILES,IsomericSMILES,InChIKey,MolecularFormula,MolecularWeight/JSON"
    ),
    "pubchem_migalastat.sdf": (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/migalastat/SDF"
    ),
    "3GXT.pdb": "https://files.rcsb.org/download/3GXT.pdb",
    "3GXE.pdb": "https://files.rcsb.org/download/3GXE.pdb",
    "3GXT.cif": "https://files.rcsb.org/download/3GXT.cif",
    "3GXE.cif": "https://files.rcsb.org/download/3GXE.cif",
    "rcsb_GLA_search.json": "https://search.rcsb.org/rcsbsearch/v2/query",
    "clinvar_esearch.json": (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        "?db=clinvar&term=GLA%5Bgene%5D&retmax=100000&retmode=json"
    ),
}


def fetch(item):
    name, url = item
    path = ROOT / name
    if path.exists() and path.stat().st_size > 100:
        return {"file": name, "status": "cached", "bytes": path.stat().st_size}
    started = time.time()
    record = {"file": name, "url": url,
              "retrieved_utc": datetime.datetime.now(datetime.timezone.utc).isoformat()}
    try:
        response = requests.get(url, timeout=(30, 180))
        response.raise_for_status()
        path.write_bytes(response.content)
        record.update(status="ok", http=response.status_code,
                      bytes=len(response.content),
                      sha256=hashlib.sha256(response.content).hexdigest())
    except Exception as exc:
        record.update(status="error", error=f"{type(exc).__name__}: {exc}")
    record["seconds"] = round(time.time() - started, 3)
    return record


if __name__ == "__main__":
    # The RCSB search is a POST and is handled separately after connectivity succeeds.
    jobs = [(k, v) for k, v in SOURCES.items() if k != "rcsb_GLA_search.json"]
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as pool:
        records = list(pool.map(fetch, jobs))
    manifest_path = ROOT / "manifest.json"
    old = []
    if manifest_path.exists():
        try:
            old = json.loads(manifest_path.read_text())
        except json.JSONDecodeError:
            pass
    (ROOT / "manifest.json").write_text(
        json.dumps(old + records, indent=2) + "\n"
    )
    for record in records:
        print(json.dumps(record, sort_keys=True))
