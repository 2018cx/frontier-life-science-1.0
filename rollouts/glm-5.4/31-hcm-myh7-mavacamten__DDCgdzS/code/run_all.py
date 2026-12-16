"""End-to-end driver. Usage: python3 run_all.py [ncbi_email]

Link 1 (disease -> target)   : ClinVar records for MYH7 + UniProt sequence/domains -> positional enrichment
Link 2 (target -> drug)      : PubChem identity of mavacamten + RCSB PDB structures of MYH7 containing a
                               ligand with the same InChIKey -> contact residues mapped to UniProt numbering
Joint                        : overlap between the ligand pocket and pathogenic missense sites
"""
import json
import os
import sys

from common import TABLES, log, write_table
from drug import fetch_drug
from stats import compare_sets, domain_enrichment, overlap_test
from structure import analyse, entries_with_ligand, search_entries
from target import fetch_target, region_of_interest
from variants import fetch_clinvar, ref_consistency

GENE, DRUG = "MYH7", "mavacamten"
AA20 = set("ACDEFGHIKLMNPQRSTVWY")


def missense_positions(rows, classes):
    out = []
    for r in rows:
        if r["classification"] in classes and r["pos"] and r["ref"] in AA20 and r["alt"] in AA20 and r["ref"] != r["alt"]:
            out.append(r["pos"])
    return sorted(set(out))


def main(email):
    summary = {"gene": GENE, "drug": DRUG}
    target = fetch_target(GENE)
    summary["target"] = {k: target[k] for k in ("accession", "protein_name", "length", "genes", "domains")}
    log(f"target: {summary['target']}")

    drug = fetch_drug(DRUG)
    summary["drug"] = drug
    if not drug["inchikey_match"]:
        raise RuntimeError("PubChem InChIKey and locally computed InChIKey disagree; stopping")

    variants = fetch_clinvar(GENE, tool="myh7_analysis", email=email)
    variants = ref_consistency(variants, target["sequence"])
    write_table(variants, "clinvar_myh7")
    plp = missense_positions(variants, {"P", "LP", "P/LP"})
    blb = missense_positions(variants, {"B", "LB", "B/LB"})
    region = [(d["start"], d["end"]) for d in region_of_interest(target["domains"])]
    summary["link1"] = {
        "region": region,
        "plp_missense": domain_enrichment(plp, region, target["length"]),
        "benign_missense": domain_enrichment(blb, region, target["length"]),
        "plp_vs_benign": compare_sets(plp, blb, region),
        "n_clinvar_rows": len(variants), "n_rows_without_protein_position": sum(r["pos"] is None for r in variants),
        "n_ref_mismatch": sum(r["ref_matches_sequence"] is False for r in variants),
        "classification_sources": sorted({str(r["class_source"]) for r in variants}),
    }
    log(f"link1: {summary['link1']}")

    entries = search_entries(target["sequence"])
    hits = entries_with_ligand(sorted({e for e, _ in entries}), drug["local_inchikey"])
    all_contacts, per_entry = [], []
    for hit in hits:
        info, rows = analyse(hit, target)
        per_entry.append(info)
        all_contacts += [r for r in rows if r.get("uniprot_pos")]
    write_table(all_contacts, "drug_pocket_contacts")
    pocket = sorted({r["uniprot_pos"] for r in all_contacts})
    # universe: UniProt positions actually observed in the analysed structures
    observed = sorted(set().union(*[set(e["observed_uniprot_positions"]) for e in per_entry])) if per_entry else []
    summary["link2"] = {"n_entries_with_ligand_by_inchikey": len(hits), "entries": per_entry,
                        "pocket_positions": pocket,
                        "universe_observed_positions": len(observed),
                        # overlap is tested within the residues actually present in the analysed structures
                        "pocket_vs_plp": overlap_test(pocket, plp, observed),
                        "pocket_vs_benign": overlap_test(pocket, blb, observed),
                        "pocket_in_region": sum(1 for p in pocket if any(a <= p <= b for a, b in region)),
                        "pocket_size": len(pocket)}
    log(f"link2: pocket positions {pocket}; overlap {summary['link2']['pocket_vs_plp']}")
    json.dump(summary, open(TABLES / "summary.json", "w"), indent=1, default=str)
    log("done")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else os.environ.get("NCBI_EMAIL", "anonymous@example.org"))
