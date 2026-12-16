"""Download source records used by the report (RCSB coordinates and GTEx medians)."""
import json
from pathlib import Path

import requests

ROOT = Path("/app")
RAW = ROOT / "data/raw"
RAW.mkdir(parents=True, exist_ok=True)
session = requests.Session()

# RCSB full-text search is used only to locate candidate coordinate records.
for term in ("dapagliflozin", "SLC5A2", "SGLT2"):
    query = {
        "query": {
            "type": "terminal",
            "service": "full_text",
            "parameters": {"value": term},
        },
        "return_type": "entry",
        "request_options": {"paginate": {"start": 0, "rows": 100}},
    }
    response = session.post(
        "https://search.rcsb.org/rcsbsearch/v2/query", json=query, timeout=60
    )
    response.raise_for_status()
    (RAW / f"rcsb_{term}.json").write_text(
        json.dumps(response.json(), indent=2)
    )

for pdb_id in ("8HEZ", "7YNK", "7YNJ"):
    response = session.get(
        f"https://files.rcsb.org/download/{pdb_id}.cif", timeout=60
    )
    response.raise_for_status()
    (RAW / f"{pdb_id}.cif").write_bytes(response.content)
    response = session.get(
        f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}", timeout=60
    )
    response.raise_for_status()
    (RAW / f"{pdb_id}_entry.json").write_text(
        json.dumps(response.json(), indent=2)
    )

# GTEx v8 gene IDs and versioned Gencode IDs are returned by its gene reference API.
for symbol, gene_id in (
    ("SLC5A2", "ENSG00000140675"),
    ("SLC5A1", "ENSG00000100170"),
):
    reference = session.get(
        "https://gtexportal.org/api/v2/reference/gene",
        params={"geneId": gene_id},
        timeout=60,
    )
    reference.raise_for_status()
    info = reference.json()["data"][0]
    medians = session.get(
        "https://gtexportal.org/api/v2/expression/medianGeneExpression",
        params={"gencodeId": info["gencodeId"], "datasetId": "gtex_v8"},
        timeout=60,
    )
    medians.raise_for_status()
    (RAW / f"gtex_{symbol}_median.json").write_text(
        json.dumps(medians.json(), indent=2)
    )
