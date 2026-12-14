#!/usr/bin/env python3
"""Fetch site-resolved CPTAC phosphoprotein measurements for TCGA-BRCA."""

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
PROFILE = "brca_tcga_pan_can_atlas_2018_phosphoprotein_quantification"


def get_json(session: requests.Session, url: str) -> object:
    for attempt in range(5):
        try:
            response = session.get(url, timeout=180)
            response.raise_for_status()
            return response.json()
        except Exception:
            if attempt == 4:
                raise
            time.sleep(2**attempt)
    raise RuntimeError(url)


def main() -> None:
    session = requests.Session()
    meta = get_json(session, f"{BASE}/generic-assay-meta/{PROFILE}")
    assert isinstance(meta, list)
    selected: list[tuple[str, str, str]] = []
    for item in meta:
        stable_id = item["stableId"]
        props = item.get("genericEntityMetaProperties", {})
        symbol = props.get("GENE_SYMBOL")
        site = props.get("PHOSPHOSITE")
        if symbol == "ERBB2" or stable_id in {
            "MAPK1_pT185_Y187",
            "MAPK3_pT202_Y204",
        }:
            selected.append((stable_id, symbol, site))
    rows: list[dict[str, object]] = []
    for stable_id, symbol, site in selected:
        values = get_json(
            session,
            f"{BASE}/generic-assay-data/{PROFILE}/generic-assay/{stable_id}",
        )
        assert isinstance(values, list)
        (RAW / f"phospho_{stable_id}.json").write_text(json.dumps(values, indent=2) + "\n")
        for item in values:
            rows.append({
                "sampleId": item["sampleId"],
                "stable_id": stable_id,
                "gene": symbol,
                "site": site,
                "value": item["value"],
            })
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "tcga_phospho_long.csv", index=False)
    summary = {
        "profile": PROFILE,
        "assays": [item[0] for item in selected],
        "values": len(table),
        "counts": table.groupby("stable_id").size().to_dict(),
    }
    (OUT / "tcga_phospho_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
