#!/usr/bin/env python3
"""Extract MYH7 variants from the gnomAD v4.1 exome and genome VCFs.

The VCFs are multi-terabyte remote files, but both are tabix indexed. pysam
uses HTTP byte-range reads to retrieve only the MYH7 interval.
"""

import csv
import json
import math
import os
from collections import Counter
from pathlib import Path

import pysam
from scipy.stats import fisher_exact

DATA = Path("/app/analysis/data")
OUT = Path("/app/analysis/results")
OUT.mkdir(parents=True, exist_ok=True)

SOURCES = {
    "exomes_v4.1": (
        "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/"
        "vcf/exomes/gnomad.exomes.v4.1.sites.chr14.vcf.bgz"
    ),
    "genomes_v4.1": (
        "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/"
        "vcf/genomes/gnomad.genomes.v4.1.sites.chr14.vcf.bgz"
    ),
}

# MYH7's canonical transcript and all nearby ClinVar records occupy this
# interval on GRCh38 (the actual interval is asserted below from ClinVar data).
REGION = ("chr14", 23_380_000, 23_445_000)

clinvar_path = OUT / "clinvar_myh7_grch38.tsv"
clinvar_rows = list(csv.DictReader(clinvar_path.open(), delimiter="\t"))
clinvar_positions = [int(r["Start"]) for r in clinvar_rows]
REGION = (
    "chr14",
    min(clinvar_positions) - 1000,
    max(int(r["Stop"]) for r in clinvar_rows) + 1000,
)

extracted = {}
for label, url in SOURCES.items():
    vf = pysam.VariantFile(url)
    vep_header = None
    for line in str(vf.header).splitlines():
        if line.startswith("##INFO=<ID=vep,"):
            vep_header = line.split("Format: ", 1)[1].split('"', 1)[0].split("|")
            break
    if vep_header is None:
        raise RuntimeError("No VEP format in gnomAD VCF header")
    idx = {name: i for i, name in enumerate(vep_header)}

    for rec in vf.fetch(*REGION):
        if not rec.alts:
            continue
        veps = rec.info.get("vep", ())
        if isinstance(veps, str):
            veps = (veps,)
        for allele_number, alt in enumerate(rec.alts, start=1):
            annotations = []
            for encoded in veps:
                fields = encoded.split("|")
                if len(fields) <= idx["CANONICAL"]:
                    continue
                if fields[idx["ALLELE_NUM"]] != str(allele_number):
                    continue
                if fields[idx["SYMBOL"]] != "MYH7":
                    continue
                if fields[idx["CANONICAL"]] != "YES":
                    continue
                annotations.append(fields)
            if not annotations:
                continue

            consequences = []
            hgvsps = []
            lof = []
            mane = []
            for fields in annotations:
                consequences.extend(c for c in fields[idx["Consequence"]].split("&") if c)
                if fields[idx["HGVSp"]]:
                    hgvsps.append(fields[idx["HGVSp"]])
                if fields[idx["LoF"]]:
                    lof.append(fields[idx["LoF"]])
                if fields[idx["MANE_SELECT"]]:
                    mane.append(fields[idx["MANE_SELECT"]])

            af = rec.info.get("AF", (None,))
            a = float(af[allele_number - 1]) if af and af[allele_number - 1] is not None else None
            grp = rec.info.get("AF_grpmax", (None,))
            g = float(grp[allele_number - 1]) if grp and grp[allele_number - 1] is not None else None
            ac = rec.info.get("AC", (None,))
            acv = int(ac[allele_number - 1]) if ac and ac[allele_number - 1] is not None else None
            an = rec.info.get("AN")
            key = (rec.chrom, rec.pos, rec.ref, alt)
            extracted[(label, key)] = {
                "dataset": label,
                "chrom": rec.chrom,
                "pos": rec.pos,
                "ref": rec.ref,
                "alt": alt,
                "af": a,
                "af_grpmax": g,
                "ac": acv,
                "an": an,
                "consequences": ",".join(sorted(set(consequences))),
                "hgvsp": ",".join(sorted(set(hgvsps))),
                "terminating_lof": ",".join(sorted(set(lof))),
                "mane_select": ",".join(sorted(set(mane))),
            }
    vf.close()

records = list(extracted.values())
fields = [
    "dataset",
    "chrom",
    "pos",
    "ref",
    "alt",
    "af",
    "af_grpmax",
    "ac",
    "an",
    "consequences",
    "hgvsp",
    "terminating_lof",
    "mane_select",
]
with (OUT / "gnomad_myh7_variants.tsv").open("w", newline="") as fh:
    writer = csv.DictWriter(fh, fields, delimiter="\t")
    writer.writeheader()
    writer.writerows(records)

# Exact matching is restricted to SNVs, for which representation and
# normalization are unambiguous.
by_key = {}
for record in records:
    key = (record["chrom"], record["pos"], record["ref"], record["alt"])
    by_key.setdefault(key, {})[record["dataset"]] = record

PLP = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}


def hcm(row):
    return "hypertrophic cardiomyopathy" in row["PhenotypeList"].lower()


def summarize(group):
    snvs = []
    for r in group:
        if (
            len(r["ReferenceAlleleVCF"]) == 1
            and len(r["AlternateAlleleVCF"]) == 1
            and r["ReferenceAlleleVCF"] != "-"
            and r["AlternateAlleleVCF"] != "-"
        ):
            key = (
                "chr" + r["Chromosome"],
                int(r["Start"]),
                r["ReferenceAlleleVCF"],
                r["AlternateAlleleVCF"],
            )
            snvs.append((r, key, by_key.get(key, {})))
    exome = [x for x in snvs if "exomes_v4.1" in x[2]]
    genome = [x for x in snvs if "genomes_v4.1" in x[2]]
    pop_afs = []
    for _, _, hit in snvs:
        vals = [
            d["af_grpmax"] if d["af_grpmax"] is not None else d["af"]
            for d in hit.values()
        ]
        vals = [v for v in vals if v is not None]
        if vals:
            pop_afs.append(max(vals))
    return {
        "snv_records": len(snvs),
        "present_in_v4.1_exomes": len(exome),
        "present_in_v4.1_genomes": len(genome),
        "absent_from_both_datasets": sum(not hit for _, _, hit in snvs),
        "present_with_af_le_1e-5": sum(v <= 1e-5 for v in pop_afs),
        "present_with_af_gt_1e-5": sum(v > 1e-5 for v in pop_afs),
        "present_with_af_gt_1e-4": sum(v > 1e-4 for v in pop_afs),
        "present_with_af_gt_1e-3": sum(v > 1e-3 for v in pop_afs),
        "max_population_af_among_matched": max(pop_afs) if pop_afs else None,
    }


plp_hcm = [
    r
    for r in clinvar_rows
    if r["ClinicalSignificance"] in PLP and hcm(r)
]
vus_hcm = [
    r
    for r in clinvar_rows
    if r["ClinicalSignificance"].startswith(("Uncertain significance", "VUS"))
    and hcm(r)
]

constraint = {}
constraint_path = DATA / "gnomad_v4.1_constraint_metrics.tsv"
with constraint_path.open() as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["gene"] == "MYH7" and r["canonical"] == "true":
            constraint = {
                k: r[k]
                for k in [
                    "gene",
                    "transcript",
                    "mane_select",
                    "lof.obs",
                    "lof.exp",
                    "lof.oe",
                    "lof.oe_ci.lower",
                    "lof.oe_ci.upper",
                    "lof.pLI",
                    "mis.obs",
                    "mis.exp",
                    "mis.oe",
                    "mis.oe_ci.lower",
                    "mis.oe_ci.upper",
                    "mis.z_score",
                    "syn.obs",
                    "syn.exp",
                    "syn.oe",
                    "syn.z_score",
                ]
            }
            break

summary = {
    "region_grch38": list(REGION),
    "variants_extracted": len(records),
    "extracted_by_dataset": dict(Counter(r["dataset"] for r in records)),
    "clinvar_plp_with_hcm": summarize(plp_hcm),
    "clinvar_vus_with_hcm": summarize(vus_hcm),
    "fisher_absence_plp_vs_vus": None,
    "gnomad_constraint_myh7_mane": constraint,
    "interpretation_limits": [
        "Absence from gnomAD is compatible with pathogenicity but is not proof of it.",
        "The comparison groups are ClinVar assertions, and ClinVar ascertainment is not a population cohort.",
    ],
}
plp_result = summary["clinvar_plp_with_hcm"]
vus_result = summary["clinvar_vus_with_hcm"]
test = fisher_exact(
    [
        [plp_result["absent_from_both_datasets"], plp_result["snv_records"] - plp_result["absent_from_both_datasets"]],
        [vus_result["absent_from_both_datasets"], vus_result["snv_records"] - vus_result["absent_from_both_datasets"]],
    ]
)
summary["fisher_absence_plp_vs_vus"] = {
    "odds_ratio": float(test.statistic),
    "two_sided_p": float(test.pvalue),
}
(OUT / "gnomad_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
