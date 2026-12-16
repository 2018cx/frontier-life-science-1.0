#!/usr/bin/env python3
"""GTEx LD and dynamic eQTL checks at the CALCA migraine-locus leads."""
import csv
import json
import os
import time

import requests

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
os.makedirs(OUT, exist_ok=True)
BASE = "https://gtexportal.org/api/v2/"
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "CGRP-reanalysis/1.0"


def get(path, params):
    last = None
    for attempt in range(8):
        try:
            response = SESSION.get(BASE + path, params=params, timeout=90)
            response.raise_for_status()
            return response.json()
        except Exception as exc:
            last = exc
            time.sleep(1 + attempt)
    raise last


def variant(rsid):
    data = get("dataset/variant", {"datasetId": "gtex_v8", "snpId": rsid, "itemsPerPage": 250})
    rows = data.get("data", [])
    return rows[0] if rows else None


def ld_rows(variant_id):
    rows = []
    page = 0
    while True:
        data = get("dataset/ldByVariant", {"variantId": variant_id, "itemsPerPage": 250, "page": page})
        rows.extend(data.get("data", []))
        info = data["paging_info"]
        if page + 1 >= info["numberOfPages"]:
            return rows
        page += 1


def pair_r2(id_a, id_b):
    values = []
    for first, second in [(id_a, id_b), (id_b, id_a)]:
        for pair, r2 in ld_rows(first):
            members = pair.split(",")
            if second in members and first in members:
                values.append(float(r2))
    return max(values) if values else None


RSIDS = [
    "rs7930346",  # UKB lead
    "rs1496162",  # GERA+UKB lead
    "rs5242",     # CALCA gene-body lead
    "rs10430834", # MVP+UKB fixed-effect lead
    "rs3829220",  # GTEx Brain_Hypothalamus CALCA eQTL lead
    "rs17567502", # GTEx Nerve_Tibial CALCA eQTL lead
]
variants = {rsid: variant(rsid) for rsid in RSIDS}
with open(f"{OUT}/gtex_v8_variant_ids.json", "w") as handle:
    json.dump(variants, handle, indent=2)

pairs = [
    ("rs7930346", "rs1496162"),
    ("rs7930346", "rs5242"),
    ("rs1496162", "rs5242"),
    ("rs10430834", "rs7930346"),
    ("rs10430834", "rs1496162"),
    ("rs10430834", "rs5242"),
    ("rs7930346", "rs3829220"),
    ("rs1496162", "rs3829220"),
    ("rs5242", "rs3829220"),
    ("rs10430834", "rs3829220"),
    ("rs7930346", "rs17567502"),
    ("rs1496162", "rs17567502"),
    ("rs5242", "rs17567502"),
]
ld_summary = []
for a, b in pairs:
    va, vb = variants[a], variants[b]
    r2 = None
    if va and vb:
        r2 = pair_r2(va["variantId"], vb["variantId"])
    ld_summary.append(
        {
            "rsid_a": a,
            "variant_a": va["variantId"] if va else None,
            "rsid_b": b,
            "variant_b": vb["variantId"] if vb else None,
            "GTEx_v8_r2": r2,
            "interpretation_if_missing": "not returned in the GTEx LD table (returned pairs have r2>=0.1)" if r2 is None else "",
        }
    )
with open(f"{OUT}/gtex_v8_CALCA_ld_pairs.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(ld_summary[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(ld_summary)

# Dynamic eQTLs are recomputed by GTEx from its genotype/expression data.
GENE = "ENSG00000110680.12"
TISSUES = ["Brain_Hypothalamus", "Nerve_Tibial"]
eqtl_rows = []
for rsid in RSIDS[:5]:
    va = variants[rsid]
    if not va:
        continue
    for tissue in TISSUES:
        data = get(
            "association/dyneqtl",
            {
                "datasetId": "gtex_v8",
                "tissueSiteDetailId": tissue,
                "gencodeId": GENE,
                "variantId": va["variantId"],
            },
        )
        eqtl_rows.append(
            {
                "rsid": rsid,
                "variantId": va["variantId"],
                "tissue": tissue,
                "gene": GENE,
                "pValue": data.get("pValue"),
                "pValueThreshold": data.get("pValueThreshold"),
                "nes": data.get("nes"),
                "tStatistic": data.get("tStatistic"),
                "maf": data.get("maf"),
                "homoRefCount": data.get("homoRefCount"),
                "hetCount": data.get("hetCount"),
                "homoAltCount": data.get("homoAltCount"),
                "n_expression_values": len(data.get("data", [])),
            }
        )
with open(f"{OUT}/gtex_v8_CALCA_dynamic_eqtl_at_GWAS_leads.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(eqtl_rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(eqtl_rows)

print("LD pairs")
for row in ld_summary:
    print(row)
print("\nDynamic eQTLs")
for row in eqtl_rows:
    print(row)

lead_tests = [row for row in eqtl_rows if row["rsid"] != "rs3829220"]
minimum = min(lead_tests, key=lambda row: row["pValue"])
print("\nMinimum p across 8 GWAS-lead x tissue tests:", minimum)
print("Bonferroni threshold for 8 tests:", 0.05 / 8)
