#!/bin/sh
set -eu
cd /app/analysis
python extract_clinvar_pk.py /app/data/raw/clinvar_20261208.vcf.gz /app/data/raw/clinvar_pkLR_20261208.json
python fetch_clinvar_esummary.py 'PKLR[gene]' /app/data/raw/clinvar_pkLR_esummary.json
python extract_clinvar_submissions.py
python analyze_biallelic.py
python analyze_hyperactivity.py
python gnomad_query.py
python gnomad_sensitivity.py
python analyze_genetics.py
python genetics_sensitivity.py
python genetics_vus_control.py
python check_sequence.py
python analyze_chem_identity.py
python summarize_pdb.py
python analyze_pdb_contacts.py
python analyze_pdb_pockets.py
python analyze_pdb_hbonds.py
python map_pdb_residues.py
python analyze_pdb_conformation.py
python pocket_variant_overlap.py
python analyze_pkm2_conservation.py
python analyze_patent.py
python make_figures.py
python make_key_results.py
