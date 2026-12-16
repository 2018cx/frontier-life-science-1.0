#!/usr/bin/env python3
"""Test CALCB expression as a possible mediator of the CALCA/CALCB GWAS peak."""
import csv
import json
import os
import time

import requests

ROOT = "/app/analysis"
OUT = f"{ROOT}/results"
BASE = "https://gtexportal.org/api/v2/"
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "CGRP-reanalysis/1.0"
GENE = "ENSG00000175868.13"
GWAS_LEADS = ["rs7930346", "rs1496162", "rs5242", "rs10430834"]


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


def all_pages(path, params):
    rows = []
    page = 0
    while True:
        data = get(path, dict(params, page=page, itemsPerPage=250))
        rows.extend(data.get("data", []))
        if page + 1 >= data["paging_info"]["numberOfPages"]:
            return rows
        page += 1


def variant(rsid):
    rows = get("dataset/variant", {"datasetId": "gtex_v8", "snpId": rsid, "itemsPerPage": 250}).get("data", [])
    return rows[0] if rows else None


def ld_map(variant_id):
    result = {}
    for pair, r2 in all_pages("dataset/ldByVariant", {"variantId": variant_id}):
        a, b = pair.split(",")
        other = b if a == variant_id else a
        result[other] = max(result.get(other, 0.0), float(r2))
    return result


eqtls = all_pages("association/singleTissueEqtl", {"datasetId": "gtex_v8", "gencodeId": GENE})
with open(f"{OUT}/gtex_v8_CALCB_significant_eqtl_allpages.json", "w") as handle:
    json.dump(eqtls, handle, indent=2)

by_tissue = {}
for row in eqtls:
    by_tissue.setdefault(row["tissueSiteDetailId"], []).append(row)
top_rows = []
for tissue, rows in sorted(by_tissue.items()):
    top = min(rows, key=lambda row: row["pValue"])
    top_rows.append(
        {
            "tissue": tissue,
            "n_significant_pairs": len(rows),
            "top_rsid": top["snpId"],
            "top_variantId": top["variantId"],
            "top_pos": top["pos"],
            "top_p": top["pValue"],
            "top_nes": top["nes"],
        }
    )
with open(f"{OUT}/gtex_v8_CALCB_egenes_top_eqtl.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(top_rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(top_rows)

eqtl_by_variant = {}
for row in eqtls:
    eqtl_by_variant.setdefault(row["variantId"], []).append(row)

ld_rows = []
for rsid in GWAS_LEADS:
    v = variant(rsid)
    if not v:
        continue
    mapping = ld_map(v["variantId"])
    candidates = []
    for variant_id, rows in eqtl_by_variant.items():
        if variant_id in mapping:
            for row in rows:
                candidates.append(
                    {
                        "gwas_lead": rsid,
                        "gwas_variantId": v["variantId"],
                        "eqtl_variantId": variant_id,
                        "eqtl_rsid": row["snpId"],
                        "eqtl_tissue": row["tissueSiteDetailId"],
                        "eqtl_p": row["pValue"],
                        "eqtl_nes": row["nes"],
                        "r2_with_gwas_lead": mapping[variant_id],
                    }
                )
    candidates.sort(key=lambda row: (-row["r2_with_gwas_lead"], row["eqtl_p"]))
    if candidates:
        ld_rows.extend(candidates)
    else:
        ld_rows.append(
            {
                "gwas_lead": rsid,
                "gwas_variantId": v["variantId"],
                "eqtl_variantId": None,
                "eqtl_rsid": None,
                "eqtl_tissue": None,
                "eqtl_p": None,
                "eqtl_nes": None,
                "r2_with_gwas_lead": None,
            }
        )
with open(f"{OUT}/gtex_v8_CALCB_eqtl_LD_with_GWAS_leads.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(ld_rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(ld_rows)

dynamic_rows = []
tissues = sorted(by_tissue)
for rsid in GWAS_LEADS + [row["top_rsid"] for row in top_rows]:
    v = variant(rsid)
    if not v:
        continue
    for tissue in tissues:
        data = get(
            "association/dyneqtl",
            {
                "datasetId": "gtex_v8",
                "tissueSiteDetailId": tissue,
                "gencodeId": GENE,
                "variantId": v["variantId"],
            },
        )
        dynamic_rows.append(
            {
                "rsid": rsid,
                "variantId": v["variantId"],
                "tissue": tissue,
                "pValue": data.get("pValue"),
                "pValueThreshold": data.get("pValueThreshold"),
                "nes": data.get("nes"),
                "maf": data.get("maf"),
                "homoRefCount": data.get("homoRefCount"),
                "hetCount": data.get("hetCount"),
                "homoAltCount": data.get("homoAltCount"),
                "n_expression_values": len(data.get("data", [])),
            }
        )
with open(f"{OUT}/gtex_v8_CALCB_dynamic_eqtl_at_GWAS_leads_and_controls.tsv", "w", newline="") as handle:
    writer = csv.DictWriter(handle, fieldnames=list(dynamic_rows[0].keys()), delimiter="\t")
    writer.writeheader()
    writer.writerows(dynamic_rows)

print("CALCB eGene tissues and top eQTL:")
for row in top_rows:
    print(row)
print("\nSignificant CALCB eQTL variants in LD with GWAS leads:")
for row in ld_rows:
    print(row)
print("\nDynamic CALCB eQTLs:")
for row in dynamic_rows:
    print(row)
