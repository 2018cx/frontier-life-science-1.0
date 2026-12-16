#!/bin/sh
# Re-run the analysis in dependency order. Existing downloads are reused.
set -eu
cd "$(dirname "$0")"
python download_data.py
python download_structures.py
python download_biostudies.py
python extract_emf.py
python geo_metadata.py GSE249925 GSE180313 GSE206978 GSE326720
python clinvar_summary.py
python clinvar_domain.py
python geo_expression.py
python geo_sensitivity.py
python gnomad_constraint.py
python gnomad_variants.py
python gtex_expression.py
python ligand_identity.py
python xb2_entries.py
python rcsb_human_entries.py
python structure_contacts.py
python structure_sequence_identity.py
python structure_compare.py
python ligand_pocket_compare.py
python pocket_region_distances.py
python pocket_conservation.py
python pocket_occupancy_control.py
python ihm_metrics.py
python mavacamten_perturbation.py
python biostudies_force.py
python pubchem_assays.py
python collect_results.py
python make_figure.py
python make_force_figure.py
