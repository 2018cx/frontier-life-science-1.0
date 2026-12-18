#!/usr/bin/env python3
"""Compare human MYH7 with the bovine and rat orthologs used in assays."""

import json
from pathlib import Path

import requests

DATA = Path("/app/analysis/data")
OUT = Path("/app/analysis/results")

accessions = {"human": "P12883", "bovine": "Q9BE39", "rat": "P02564"}
records = {}
for species, accession in accessions.items():
    path = DATA / f"uniprot_{accession}.json"
    if not path.exists():
        response = requests.get(f"https://rest.uniprot.org/uniprotkb/{accession}.json", timeout=30)
        response.raise_for_status()
        path.write_text(response.text)
    records[species] = json.loads(path.read_text())

human = records["human"]["sequence"]["value"]
motor_start, motor_end = 85, 778
rcsb = json.loads((OUT / "rcsb_analysis.json").read_text())
pocket = sorted(
    x["uniprot_position"]
    for x in rcsb["contact_site_union_le_4A"]
    if x["structures_with_contact"] >= 5
)


def compare(other):
    identity = [
        i for i, (a, b) in enumerate(zip(human, other), start=1) if a == b
    ]
    motor_positions = range(motor_start, motor_end + 1)
    motor_identity = [p for p in motor_positions if human[p - 1] == other[p - 1]]
    pocket_identity = [p for p in pocket if human[p - 1] == other[p - 1]]
    pocket_differences = [
        {
            "position": p,
            "human": human[p - 1],
            "ortholog": other[p - 1],
        }
        for p in pocket
        if human[p - 1] != other[p - 1]
    ]
    return {
        "ortholog_length": len(other),
        "identical_positions": len(identity),
        "aligned_positions": min(len(human), len(other)),
        "global_identity": len(identity) / min(len(human), len(other)),
        "motor_identity": len(motor_identity) / (motor_end - motor_start + 1),
        "core_pocket_identical": len(pocket_identity),
        "core_pocket_compared": len(pocket),
        "core_pocket_differences": pocket_differences,
    }

summary = {
    "uniprot_accessions": accessions,
    "human_motor_domain": [motor_start, motor_end],
    "core_pocket_positions": pocket,
    "comparisons": {
        species: compare(records[species]["sequence"]["value"])
        for species in ("bovine", "rat")
    },
}
(OUT / "species_sequence_context.json").write_text(json.dumps(summary, indent=2) + "\n")
print(json.dumps(summary, indent=2))
