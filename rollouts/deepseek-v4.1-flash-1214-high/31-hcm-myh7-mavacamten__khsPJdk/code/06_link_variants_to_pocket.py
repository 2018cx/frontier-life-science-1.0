#!/usr/bin/env python3
"""Test whether confidently pathogenic HCM residues are enriched in the drug pocket."""

import csv
import json
from pathlib import Path

from scipy.stats import fisher_exact

OUT = Path("/app/analysis/results")
clinvar = list(csv.DictReader((OUT / "clinvar_myh7_grch38.tsv").open(), delimiter="\t"))
rcsb = json.loads((OUT / "rcsb_analysis.json").read_text())

core_pocket = {
    x["uniprot_position"]
    for x in rcsb["contact_site_union_le_4A"]
    if x["structures_with_contact"] >= 5
}
all_pocket = {x["uniprot_position"] for x in rcsb["contact_site_union_le_4A"]}

PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}


def hcm(row):
    return "hypertrophic cardiomyopathy" in row["PhenotypeList"].lower()


def group(predicate):
    rows = [
        r
        for r in clinvar
        if predicate(r) and hcm(r) and r["_protein_pos"]
    ]
    positions = {int(r["_protein_pos"]) for r in rows}
    pocket_rows = [r for r in rows if int(r["_protein_pos"]) in core_pocket]
    return {
        "variant_records": len(rows),
        "unique_protein_positions": len(positions),
        "unique_positions_in_core_pocket": sorted(positions & core_pocket),
        "variant_records_in_core_pocket": len(pocket_rows),
        "records": [
            {
                "protein_position": int(r["_protein_pos"]),
                "classification": r["ClinicalSignificance"],
                "name": r["Name"],
            }
            for r in pocket_rows
        ],
    }


plp = group(lambda r: r["ClinicalSignificance"] in PLP)
vus = group(
    lambda r: r["ClinicalSignificance"].startswith(
        ("Uncertain significance", "VUS")
    )
)
test = fisher_exact(
    [
        [len(plp["unique_positions_in_core_pocket"]), plp["unique_protein_positions"] - len(plp["unique_positions_in_core_pocket"])],
        [len(vus["unique_positions_in_core_pocket"]), vus["unique_protein_positions"] - len(vus["unique_positions_in_core_pocket"])],
    ]
)

summary = {
    "core_pocket_definition": "Within 4 A of XB2 in at least 5 of 6 mavacamten-bound structures",
    "core_pocket_positions": sorted(core_pocket),
    "all_observed_contact_positions": sorted(all_pocket),
    "plp_hcm": plp,
    "vus_hcm": vus,
    "fisher_core_pocket_unique_positions_plp_vs_vus": {
        "odds_ratio": float(test.statistic),
        "two_sided_p": float(test.pvalue),
    },
    "interpretation": "The pocket is in the target domain, but HCM-causing residues are not selectively concentrated in the direct-contact set.",
}
(OUT / "pocket_variant_link.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
