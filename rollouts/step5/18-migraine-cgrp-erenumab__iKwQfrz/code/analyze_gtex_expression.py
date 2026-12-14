#!/usr/bin/env python3
import json
from pathlib import Path

import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry


OUT = Path("/app/analysis/gtex")
OUT.mkdir(parents=True, exist_ok=True)
SESSION = requests.Session()
SESSION.mount("https://", HTTPAdapter(max_retries=Retry(total=8, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504], allowed_methods=["GET"])))
GENES = {
    "CALCA": "ENSG00000110680.12",
    "CALCB": "ENSG00000175868.13",
    "CALCRL": "ENSG00000064989.12",
    "RAMP1": "ENSG00000132329.10",
    "TRPM8": "ENSG00000144481.16",
}
TISSUES = ["Nerve_Tibial", "Brain_Cortex", "Whole_Blood", "Artery_Aorta"]
BASE = "https://gtexportal.org/api/v2/expression/medianGeneExpression"

rows = []
for gene, gencode_id in GENES.items():
    for tissue in TISSUES:
        response = SESSION.get(BASE, params={"gencodeId": gencode_id, "datasetId": "gtex_v8", "tissueSiteDetailId": tissue, "page": 0, "size": 250}, timeout=90)
        response.raise_for_status()
        payload = response.json()
        (OUT / f"median_expression_{gene}__{tissue}.json").write_text(json.dumps(payload, indent=2))
        for item in payload["data"]:
            rows.append({"gene": gene, "gencode_id": gencode_id, "tissue": tissue, "median_tpm": item["median"], "unit": item["unit"]})
        print(gene, tissue, payload["data"], flush=True)

pd.DataFrame(rows).to_csv(OUT / "median_expression.tsv", sep="\t", index=False)
