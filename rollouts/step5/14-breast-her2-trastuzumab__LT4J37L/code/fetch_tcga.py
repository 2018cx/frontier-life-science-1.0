#!/usr/bin/env python3
"""Fetch TCGA-BRCA molecular profiles from the cBioPortal public API."""

from __future__ import annotations

import json
import pathlib
import time

import pandas as pd
import requests


ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis" / "results"
RAW = ROOT / "data" / "tcga"
BASE = "https://www.cbioportal.org/api"
STUDY = "brca_tcga_pan_can_atlas_2018"
PROFILES = {
    "expression": f"{STUDY}_rna_seq_v2_mrna",
    "gistic": f"{STUDY}_gistic",
    "log2cna": f"{STUDY}_log2CNA",
    "protein": f"{STUDY}_protein_quantification",
    "phosphoprotein": f"{STUDY}_phosphoprotein_quantification",
    "rppa": f"{STUDY}_rppa",
}
GENES = {
    "ERBB2": 2064,
    "GRB7": 2886,
    "STARD3": 10948,
    "MIEN1": 84299,
    "NR1D1": 9572,
    "PGAP3": 93210,
    "MED1": 5469,
    "ERBB3": 2065,
    "EGFR": 1956,
    "ERBB4": 2066,
    "MAPK1": 5594,
    "MAPK3": 5595,
    "AKT1": 207,
    "AKT2": 208,
    "MTOR": 2475,
    "PIK3CA": 5290,
    "PTEN": 5728,
    "ESR1": 2099,
    "PGR": 5241,
    "GAPDH": 2597,
    "ACTB": 60,
    "TUBB": 203068,
    "RPLP0": 6175,
    "RPL5": 6125,
    "POLR2A": 5430,
    "PSMA1": 5682,
}


def request_json(session: requests.Session, method: str, url: str, **kwargs: object) -> object:
    last_error: Exception | None = None
    for attempt in range(5):
        try:
            response = session.request(method, url, timeout=180, **kwargs)
            response.raise_for_status()
            return response.json()
        except Exception as error:
            last_error = error
            time.sleep(2**attempt)
    raise RuntimeError(f"Request failed: {url}") from last_error


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    RAW.mkdir(parents=True, exist_ok=True)
    session = requests.Session()
    samples = request_json(
        session,
        "GET",
        f"{BASE}/studies/{STUDY}/samples",
        params={"pageSize": 10000},
    )
    assert isinstance(samples, list)
    sample_table = pd.DataFrame(samples)
    sample_table.to_csv(OUT / "tcga_sample_metadata.csv", index=False)
    (RAW / "samples.json").write_text(json.dumps(samples, indent=2) + "\n")

    payload = {
        "molecularProfileIds": list(PROFILES.values()),
        "entrezGeneIds": list(GENES.values()),
    }
    data = request_json(
        session,
        "POST",
        f"{BASE}/molecular-data/fetch",
        json=payload,
    )
    assert isinstance(data, list)
    (RAW / "molecular_data.json").write_text(json.dumps(data, indent=2) + "\n")
    table = pd.DataFrame(data)
    if table.empty:
        raise RuntimeError("No molecular data returned")
    symbol_map = {entrez: symbol for symbol, entrez in GENES.items()}
    profile_map = {profile: name for name, profile in PROFILES.items()}
    table["gene"] = table["entrezGeneId"].map(symbol_map)
    table["profile"] = table["molecularProfileId"].map(profile_map)
    table = table[["sampleId", "patientId", "profile", "gene", "value"]]
    table.to_csv(OUT / "tcga_molecular_long.csv", index=False)

    subtype = request_json(
        session,
        "GET",
        f"{BASE}/studies/{STUDY}/clinical-data",
        params={"clinicalAttributeId": "SUBTYPE", "pageSize": 10000},
    )
    (RAW / "subtype_clinical.json").write_text(json.dumps(subtype, indent=2) + "\n")
    pd.DataFrame(subtype).to_csv(OUT / "tcga_subtype_clinical.csv", index=False)

    summary = {
        "study": STUDY,
        "profiles": PROFILES,
        "genes": GENES,
        "samples": len(samples),
        "molecular_values": len(table),
        "counts_by_profile": table.groupby("profile").size().to_dict(),
        "subtype_values": len(subtype) if isinstance(subtype, list) else None,
    }
    (OUT / "tcga_fetch_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
