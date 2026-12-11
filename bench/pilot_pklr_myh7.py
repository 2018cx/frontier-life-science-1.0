#!/usr/bin/env python3
"""Maintainer-only evidence-route pilot; not part of either agent image."""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from math import dist
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
PDB = "https://files.rcsb.org/download"
PATHOGENIC = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}
VARIANTS = {
    "PKLR": ({"C0340968"}, r"\bdeficiency of pyruvate kinase\b|\bpyruvate kinase deficiency\b"),
    "MYH7": ({"C0007194"}, r"\bhypertrophic cardiomyopathy\b|\bcardiomyopathy, hypertrophic\b"),
}
STRUCTURES = {
    "8XFD": (("WV2", "FBP"), "ABCD"),
    "9GZ1": (("XB2", "ADP"), "AB"),
    "9GZ2": (("XB2", "ADP"), "A"),
}
AA3 = dict(zip(
    "ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR".split(),
    "ACDEFGHIKLMNPQRSTVWY",
))


class Archive:
    def __init__(self, cache: Path):
        self.cache = cache
        self.sources = {}
        cache.mkdir(parents=True, exist_ok=True)

    def get(self, key: str, url: str) -> bytes:
        path = self.cache / key
        if not path.exists():
            if url.startswith(EUTILS):
                time.sleep(0.36)
            with urlopen(Request(url, headers={"User-Agent": "FLSBenchEvidencePilot/1.0"}), timeout=45) as response:
                path.write_bytes(response.read())
        data = path.read_bytes()
        self.sources[key] = {"url": url, "sha256": hashlib.sha256(data).hexdigest()}
        return data

    def clinvar(self, method: str, key: str, **params):
        query = urlencode({"db": "clinvar", "retmode": "json", **params})
        return json.loads(self.get(key, f"{EUTILS}/{method}.fcgi?{query}"))


def variant_evidence(archive: Archive, gene: str) -> dict:
    trait_ids, pattern = VARIANTS[gene]
    term = f"{gene}[gene] AND (clinsig_pathogenic[prop] OR clinsig_likely_pathogenic[prop])"
    search = archive.clinvar("esearch", f"{gene}-search.json", retmax=1000, term=term)["esearchresult"]
    ids = search["idlist"]
    if len(ids) != len(set(ids)) or len(ids) != int(search["count"]) or not ids:
        raise ValueError(f"{gene}: incomplete or ambiguous variant search")
    eligible = []
    for offset in range(0, len(ids), 50):
        batch = ids[offset:offset + 50]
        summaries = archive.clinvar("esummary", f"{gene}-{offset:04}.json", id=",".join(batch))["result"]
        if set(summaries["uids"]) != set(batch):
            raise ValueError(f"{gene}: missing variant summaries")
        for uid in batch:
            item = summaries[uid]
            if {x["symbol"] for x in item.get("genes", [])} != {gene}:
                continue
            if len(item.get("variation_set", [])) != 1:
                continue
            entry = item["germline_classification"]
            if entry["description"].lower() not in PATHOGENIC:
                continue
            matched = [
                trait for trait in entry["trait_set"]
                if re.search(pattern, trait["trait_name"], re.IGNORECASE)
                or any(x["db_source"] == "MedGen" and x["db_id"] in trait_ids
                       for x in trait["trait_xrefs"])
            ]
            if matched:
                eligible.append(item)
    if not eligible:
        raise ValueError(f"{gene}: no eligible phenotype-matched records")
    return {
        "initial_variant_records": len(ids),
        "aggregate_P_LP_and_matched_trait": len(eligible),
        "records_with_multiple_reviewing_submitters_or_expert_panel": sum(
            x["germline_classification"]["review_status"] in {
                "criteria provided, multiple submitters, no conflicts", "reviewed by expert panel",
            } for x in eligible
        ),
        "consequences": dict(sorted(Counter(
            consequence for x in eligible for consequence in set(x["molecular_consequence_list"])
        ).items())),
    }


def structure_evidence(archive: Archive, pdb: str) -> dict:
    ligands, chains = STRUCTURES[pdb]
    lines = archive.get(f"{pdb}.pdb", f"{PDB}/{pdb}.pdb").decode("ascii").splitlines()
    protein = defaultdict(list)
    small_molecules = defaultdict(list)
    for line in lines:
        if line[:6] not in {"ATOM  ", "HETATM"} or line[76:78].strip() in {"H", "D"}:
            continue
        if line[16] not in {" ", "A"}:
            continue
        chain, aa, number = line[21], line[17:20], line[22:27].strip()
        xyz = tuple(float(line[i:i + 8]) for i in (30, 38, 46))
        if line.startswith("ATOM") and chain in chains:
            protein[(chain, number, aa)].append(xyz)
        elif line.startswith("HETATM") and aa in ligands:
            small_molecules[(aa, chain, number)].append(xyz)
    if {key[0] for key in small_molecules} != set(ligands) or not protein:
        raise ValueError(f"{pdb}: missing expected polymers or ligands")
    contacts = {}
    for ligand, xyz in small_molecules.items():
        near = {}
        for residue, coords in protein.items():
            nearest = min(dist(a, b) for a in xyz for b in coords)
            if nearest <= 4:
                near[":".join(residue)] = round(nearest, 3)
        if not near:
            raise ValueError(f"{pdb}: no protein contacts for {ligand}")
        contacts[":".join(ligand)] = near
    drug, control = ligands
    return {
        "polymer_dbrefs": [line.strip() for line in lines if line.startswith("DBREF ")],
        "contacts_angstrom": contacts,
        "minimum_drug_control_distance_angstrom": round(min(
            dist(a, b)
            for key1, points1 in small_molecules.items() if key1[0] == drug
            for key2, points2 in small_molecules.items() if key2[0] == control
            for a in points1 for b in points2
        ), 3),
    }


def pklr_isoform_mapping(archive: Archive, structure: dict) -> dict:
    def sequence(accession: str) -> str:
        url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
        return "".join(archive.get(f"{accession}.fasta", url).decode("ascii").splitlines()[1:])

    red_cell, liver = sequence("P30613"), sequence("P30613-2")
    coordinate_file = (archive.cache / "8XFD.pdb").read_text(encoding="ascii")
    construct = "".join(
        AA3[residue]
        for line in coordinate_file.splitlines()
        if line.startswith("SEQRES") and line[11] == "A"
        for residue in line[19:70].split()
    )
    if construct != liver:
        raise ValueError("8XFD polymer sequence does not match PKL")
    for offset, (a, b) in enumerate(zip(reversed(red_cell), reversed(liver))):
        if a != b:
            break
    else:
        offset = min(len(red_cell), len(liver))
    shared = offset
    if shared == 0:
        raise ValueError("PKLR isoforms have no shared C-terminal sequence")
    mappings = {}
    for lig, contacts in structure["contacts_angstrom"].items():
        if not lig.startswith("WV2:"):
            continue
        for label in contacts:
            _, number, name = label.split(":")
            # The 8XFD DBREF maps author position -1 to construct position 1.
            liver_pos = int(number) + 2
            red_cell_pos = liver_pos + len(red_cell) - len(liver)
            if liver_pos <= len(liver) - shared or red_cell[red_cell_pos - 1] != AA3[name]:
                raise ValueError(f"8XFD contact {label} does not map into the shared PKLR sequence")
            mappings[label] = red_cell_pos
    return {"shared_suffix_residues": shared, "contact_mapping": mappings}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True)
    args = parser.parse_args()
    archive = Archive(args.cache)
    structures = {pdb: structure_evidence(archive, pdb) for pdb in STRUCTURES}
    variants = {gene: variant_evidence(archive, gene) for gene in VARIANTS}
    mapping = pklr_isoform_mapping(archive, structures["8XFD"])
    print(json.dumps({
        "variants": variants, "structures": structures,
        "pklr_pocket_mapping": mapping, "sources": archive.sources,
    }, indent=2))


if __name__ == "__main__":
    main()
