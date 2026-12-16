#!/bin/sh
set -eu
cd /app
python3 analysis/scripts/consolidate_clinvar.py > analysis/results/consolidate_clinvar.stdout.txt
python3 analysis/scripts/analyze_gnomad.py > analysis/results/analyze_gnomad.stdout.txt
python3 analysis/scripts/map_variants_structure.py > analysis/results/map_variants_structure.stdout.txt
python3 analysis/scripts/compare_clinvar_gnomad.py > analysis/results/compare_clinvar_gnomad.stdout.txt
python3 analysis/scripts/variant_structure_sensitivity.py > analysis/results/variant_structure_sensitivity.stdout.txt
python3 analysis/scripts/chemical_identity.py > analysis/results/chemical_identity.stdout.txt
python3 analysis/scripts/ligand_validation.py > analysis/results/ligand_validation.stdout.txt
python3 analysis/scripts/ligand_contacts.py > analysis/results/ligand_contacts.stdout.txt
python3 analysis/scripts/contact_consensus.py > analysis/results/contact_consensus.stdout.txt
python3 analysis/scripts/control_ligand_contacts.py > analysis/results/control_ligand_contacts.stdout.txt
python3 analysis/scripts/inventory_ligands.py > analysis/results/inventory_ligands.stdout.txt
python3 analysis/scripts/conformation.py > analysis/results/conformation.stdout.txt
python3 analysis/scripts/pocket_residue_changes.py > analysis/results/pocket_residue_changes.stdout.txt
python3 analysis/scripts/offtarget_contacts.py > analysis/results/offtarget_contacts.stdout.txt
python3 analysis/scripts/offtarget_sequence_checks.py > analysis/results/offtarget_sequence_checks.stdout.txt
python3 analysis/scripts/dgj_structure_inventory.py > analysis/results/dgj_structure_inventory.stdout.txt
python3 analysis/scripts/glycosidase_sequence_similarity.py > analysis/results/glycosidase_sequence_similarity.stdout.txt
python3 analysis/scripts/fit_pubchem_qhts.py > analysis/results/fit_pubchem_qhts.stdout.txt
python3 analysis/scripts/sequence_identity.py > analysis/results/sequence_identity.stdout.txt
python3 analysis/scripts/make_variant_figure.py > analysis/results/make_variant_figure.stdout.txt
python3 analysis/scripts/write_variant_pdb.py > analysis/results/write_variant_pdb.stdout.txt
python3 analysis/scripts/summarize_evidence.py > analysis/results/summarize_evidence.stdout.txt
