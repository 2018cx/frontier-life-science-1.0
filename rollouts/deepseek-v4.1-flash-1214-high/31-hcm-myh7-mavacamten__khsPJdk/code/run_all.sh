#!/bin/sh
set -eu
cd /app
python analysis/00_fetch_inputs.py
python analysis/01_clinvar_disease.py
python analysis/02_gnomad_rare_variants.py
python analysis/03_rcsb_drug_target.py
python analysis/04_geo_mavacamten.py
python analysis/05_patent_motor_assays.py
python analysis/06_link_variants_to_pocket.py
python analysis/07_species_sequence_context.py
python analysis/08_human_myh7_cell_model.py
