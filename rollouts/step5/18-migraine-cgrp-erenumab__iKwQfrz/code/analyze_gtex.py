#!/usr/bin/env python3
import json
from pathlib import Path

import pandas as pd
import requests


OUT = Path("/app/analysis/gtex")
OUT.mkdir(parents=True, exist_ok=True)
BASE = "https://gtexportal.org/api/v2/association/singleTissueEqtlByLocation"
QUERIES = [
    ("CALCA", "Brain_Cortex", "chr11", 14_880_000, 15_090_000),
    ("CALCA", "Nerve_Tibial", "chr11", 14_880_000, 15_090_000),
    ("CALCA", "Whole_Blood", "chr11", 14_880_000, 15_090_000),
    ("CALCA", "Artery_Aorta", "chr11", 14_880_000, 15_090_000),
    ("CALCB", "Brain_Cortex", "chr11", 14_880_000, 15_090_000),
    ("CALCB", "Nerve_Tibial", "chr11", 14_880_000, 15_090_000),
    ("CALCB", "Whole_Blood", "chr11", 14_880_000, 15_090_000),
    ("CALCB", "Artery_Aorta", "chr11", 14_880_000, 15_090_000),
    ("CALCRL", "Brain_Cortex", "chr2", 186_900_000, 187_900_000),
    ("CALCRL", "Nerve_Tibial", "chr2", 186_900_000, 187_900_000),
    ("CALCRL", "Whole_Blood", "chr2", 186_900_000, 187_900_000),
    ("CALCRL", "Artery_Aorta", "chr2", 186_900_000, 187_900_000),
]

all_rows = []
summary = []
for gene, tissue, chrom, start, end in QUERIES:
    params = {
        "tissueSiteDetailId": tissue,
        "chromosome": chrom,
        "start": start,
        "end": end,
        "datasetId": "gtex_v8",
    }
    response = requests.get(BASE, params=params, timeout=120)
    response.raise_for_status()
    (OUT / f"{gene}__{tissue}.json").write_text(json.dumps(response.json(), indent=2))
    rows = response.json()["singleTissueEqtl"]
    own = [row for row in rows if row["geneSymbol"] == gene]
    if rows:
        pd.DataFrame(rows).to_csv(OUT / f"{gene}__{tissue}.all_genes.tsv", sep="\t", index=False)
    if own:
        frame = pd.DataFrame(own)
        frame.to_csv(OUT / f"{gene}__{tissue}.own_gene.tsv", sep="\t", index=False)
        all_rows.extend(own)
        best = min(own, key=lambda row: row["pValue"])
        print(gene, tissue, "own_eqtls", len(own), "best", best["snpId"], best["pValue"], flush=True)
    else:
        best = None
        print(gene, tissue, "own_eqtls", 0, flush=True)
    summary.append({
        "gene": gene,
        "tissue": tissue,
        "region": f"{chrom}:{start}-{end}",
        "n_all_gene_eqtls": len(rows),
        "n_own_gene_eqtls": len(own),
        "best_variant": best["snpId"] if best else None,
        "best_p": best["pValue"] if best else None,
        "best_nes": best["nes"] if best else None,
    })

pd.DataFrame(summary).to_csv(OUT / "eqtl_summary.tsv", sep="\t", index=False)
pd.DataFrame(all_rows).drop_duplicates().to_csv(OUT / "all_own_gene_eqtls.tsv", sep="\t", index=False)
