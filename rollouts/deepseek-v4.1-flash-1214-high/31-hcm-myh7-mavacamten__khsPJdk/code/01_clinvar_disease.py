#!/usr/bin/env python3
"""Quantify how ClinVar's MYH7 variation differs across clinical phenotypes.

This uses only variation records from NCBI's current variant_summary table.
It treats ClinVar classifications as asserted clinical evidence, not as an
independent reconstruction of clinical causality.
"""

import csv
import gzip
import json
import math
import re
from collections import Counter
from pathlib import Path

DATA = Path("/app/analysis/data")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

CLINVAR = DATA / "clinvar_variant_summary.txt.gz"
UNIPROT = DATA / "uniprot_P12883.json"


def has_term(text: str, pattern: str) -> bool:
    return re.search(pattern, text, flags=re.I) is not None


def protein_position(name: str):
    """Return the first amino-acid position in a ClinVar HGVS protein change."""
    m = re.search(r"p\.\(?([A-Z][a-z]{2})(\d+)", name)
    return int(m.group(2)) if m else None


rows = []
with gzip.open(CLINVAR, "rt", encoding="utf-8", errors="replace") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    for row in reader:
        if row["GeneSymbol"] == "MYH7" and row["Assembly"] == "GRCh38":
            row["_protein_pos"] = protein_position(row["Name"])
            rows.append(row)

# The current ClinVar table has one aggregate row per variation. Guard against
# a format change by explicitly deduplicating.
by_id = {r["VariationID"]: r for r in rows}
rows = list(by_id.values())

uniprot = json.loads(UNIPROT.read_text())
domains = []
for feature in uniprot["features"]:
    if feature["type"] == "Domain":
        domains.append(
            {
                "description": feature.get("description", ""),
                "start": feature["location"]["start"]["value"],
                "end": feature["location"]["end"]["value"],
            }
        )
motor = next(d for d in domains if d["description"] == "Myosin motor")
motor_start, motor_end = motor["start"], motor["end"]


def is_pathogenic(row):
    # ClinSigSimple is a legacy numeric code and does not reliably match the
    # aggregate text in current ClinVar releases (some VUS and conflicting
    # records receive code 1). Use the displayed aggregate classification.
    return row["ClinicalSignificance"] in {
        "Pathogenic",
        "Likely pathogenic",
        "Pathogenic/Likely pathogenic",
    }


def is_vus(row):
    return row["ClinicalSignificance"].startswith(("Uncertain significance", "VUS"))


def is_conflicting(row):
    return row["ClinicalSignificance"].startswith("Conflicting")


def hcm(row):
    return has_term(row["PhenotypeList"], r"hypertrophic cardiomyopathy|\bHCM\b")


def other_disease(row):
    return (
        has_term(row["PhenotypeList"], r"dilated cardiomyopathy|\bDCM\b")
        or has_term(row["PhenotypeList"], r"myosin storage|skeletal myopathy|fiber type disproportion")
        or has_term(row["PhenotypeList"], r"left ventricular noncompaction")
    )


def motor_variant(row):
    p = row["_protein_pos"]
    return p is not None and motor_start <= p <= motor_end


plp = [r for r in rows if is_pathogenic(r)]
plp_hcm = [r for r in plp if hcm(r)]
plp_hcm_only = [r for r in plp if hcm(r) and not other_disease(r)]
plp_other_no_hcm = [r for r in plp if not hcm(r) and other_disease(r)]
vus_hcm = [r for r in rows if is_vus(r) and hcm(r)]


def fisher_two_sided(a, b, c, d):
    """Fisher's exact test from hypergeometric probabilities."""
    n = a + b + c + d
    row1 = a + b
    col1 = a + c

    def prob(x):
        return math.comb(row1, x) * math.comb(n - row1, col1 - x) / math.comb(n, col1)

    lo, hi = max(0, col1 - (n - row1)), min(row1, col1)
    observed = prob(a)
    return sum(prob(x) for x in range(lo, hi + 1) if prob(x) <= observed)


def motor_table(group):
    m_pos = sum(motor_variant(r) and r["_protein_pos"] is not None for r in group)
    non_pos = sum(not motor_variant(r) and r["_protein_pos"] is not None for r in group)
    return [m_pos, non_pos]


plp_tbl = motor_table(plp_hcm)
other_tbl = motor_table(plp_other_no_hcm)
vus_tbl = motor_table(vus_hcm)

summary = {
    "source": str(CLINVAR),
    "grch38_unique_myh7_variations": len(rows),
    "classification_counts": dict(Counter(r["ClinicalSignificance"] for r in rows)),
    "variation_type_counts": dict(Counter(r["Type"] for r in rows)),
    "pathogenic_or_likely_pathogenic_all": len(plp),
    "pathogenic_or_likely_pathogenic_with_hcm_phenotype": len(plp_hcm),
    "pathogenic_or_likely_pathogenic_hcm_without_other_myh7_disease": len(plp_hcm_only),
    "pathogenic_or_likely_pathogenic_other_myh7_disease_without_hcm": len(plp_other_no_hcm),
    "vus_with_hcm_phenotype": len(vus_hcm),
    "conflicting_with_hcm_phenotype": sum(is_conflicting(r) and hcm(r) for r in rows),
    "uniprot_motor_domain": motor,
    "protein_position_parsed": sum(r["_protein_pos"] is not None for r in rows),
    "motor_distribution": {
        "plp_hcm": {
            "motor": plp_tbl[0],
            "outside_motor": plp_tbl[1],
            "fraction_motor": plp_tbl[0] / sum(plp_tbl),
        },
        "plp_other_myh7_disease_no_hcm": {
            "motor": other_tbl[0],
            "outside_motor": other_tbl[1],
            "fraction_motor": other_tbl[0] / sum(other_tbl) if sum(other_tbl) else None,
        },
        "vus_hcm": {
            "motor": vus_tbl[0],
            "outside_motor": vus_tbl[1],
            "fraction_motor": vus_tbl[0] / sum(vus_tbl) if sum(vus_tbl) else None,
        },
    },
    "fisher_plp_hcm_vs_vus_hcm_motor_enrichment_p": fisher_two_sided(
        plp_tbl[0], plp_tbl[1], vus_tbl[0], vus_tbl[1]
    ),
    "fisher_plp_hcm_vs_other_myh7_disease_motor_enrichment_p": fisher_two_sided(
        plp_tbl[0], plp_tbl[1], other_tbl[0], other_tbl[1]
    )
    if sum(other_tbl)
    else None,
}

# Preserve the rows needed for matching to gnomAD and inspection.
fields = [
    "VariationID",
    "Type",
    "Name",
    "_protein_pos",
    "ClinicalSignificance",
    "ClinSigSimple",
    "PhenotypeList",
    "Chromosome",
    "Start",
    "Stop",
    "ReferenceAlleleVCF",
    "AlternateAlleleVCF",
    "ReviewStatus",
    "NumberSubmitters",
]
with (OUT / "clinvar_myh7_grch38.tsv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
    w.writeheader()
    w.writerows(rows)

(OUT / "clinvar_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
