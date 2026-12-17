"""Retrieve ClinVar variant records relevant to HAE and summarize them.

The script uses NCBI E-utilities directly. Its output is a snapshot of
variation-level records, not an assertion that ClinVar is a complete disease
catalog.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw"
OUT = ROOT / "results"
RAW.mkdir(exist_ok=True)
OUT.mkdir(exist_ok=True)

# Positive hereditary-angioedema genes plus representative coagulation
# proteases for a specificity comparison.
GENES = [
    "SERPING1",
    "F12",
    "KLKB1",
    "KNG1",
    "PLG",
    "ANGPT1",
    "MYOF",
    "HS3ST6",
    "CPN1",
    "F2",
    "F7",
    "F9",
    "F10",
    "F11",
]
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
S = requests.Session()
S.headers["User-Agent"] = "KLKB1-HAE-evidence-analysis/1.0 (research)"


def fetch_gene(gene: str) -> dict:
    term = f'{gene}[gene] AND "hereditary angioedema"[disorder]'
    r = S.get(
        f"{BASE}/esearch.fcgi",
        params={"db": "clinvar", "term": term, "retmode": "json", "retmax": 10000},
        timeout=60,
    )
    r.raise_for_status()
    search = r.json()["esearchresult"]
    ids = search.get("idlist", [])
    records = []
    for start in range(0, len(ids), 200):
        batch = ids[start : start + 200]
        if not batch:
            continue
        r = S.get(
            f"{BASE}/esummary.fcgi",
            params={"db": "clinvar", "id": ",".join(batch), "retmode": "json"},
            timeout=60,
        )
        r.raise_for_status()
        data = r.json()["result"]
        records.extend(data[x] for x in data["uids"])
        time.sleep(0.35)
    return {"term": term, "reported_count": int(search["count"]), "records": records}


all_data = {}
for gene in GENES:
    result = fetch_gene(gene)
    all_data[gene] = result
    (RAW / f"clinvar_{gene}_HAE.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n"
    )
    print(gene, result["reported_count"], len(result["records"]))
    time.sleep(0.35)

(RAW / "clinvar_HAE_genes.json").write_text(
    json.dumps(all_data, indent=2, sort_keys=True) + "\n"
)

rows = []
for gene, result in all_data.items():
    classifications = {}
    reviews = {}
    consequences = {}
    trait_names = set()
    for rec in result["records"]:
        gc = rec.get("germline_classification", {})
        label = gc.get("description", "Unclassified")
        classifications[label] = classifications.get(label, 0) + 1
        review = gc.get("review_status", "not provided")
        reviews[review] = reviews.get(review, 0) + 1
        for consequence in rec.get("molecular_consequence_list", []) or [
            "not provided"
        ]:
            consequences[consequence] = consequences.get(consequence, 0) + 1
        for trait in gc.get("trait_set", []):
            trait_names.add(trait.get("trait_name", ""))
    p_lp = sum(
        n
        for label, n in classifications.items()
        if label in {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
    )
    rows.append(
        {
            "gene": gene,
            "clinvar_esearch_count": result["reported_count"],
            "records_downloaded": len(result["records"]),
            "P_or_LP_records": p_lp,
            "classification_counts": classifications,
            "review_status_counts": reviews,
            "consequence_counts": consequences,
            "trait_names": sorted(x for x in trait_names if x),
        }
    )

(OUT / "clinvar_HAE_summary.json").write_text(
    json.dumps(rows, indent=2, sort_keys=True) + "\n"
)
print("\nSUMMARY")
for row in rows:
    print(
        f"{row['gene']:8} queried={row['clinvar_esearch_count']:4} "
        f"downloaded={row['records_downloaded']:4} "
        f"P/LP={row['P_or_LP_records']:4} "
        f"classification={row['classification_counts']}"
    )
