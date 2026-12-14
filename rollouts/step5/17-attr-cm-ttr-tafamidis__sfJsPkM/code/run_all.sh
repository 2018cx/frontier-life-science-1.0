#!/bin/sh
set -eu

cd /app
python3 analysis/code/fetch_data.py > analysis/results/fetch_run.log
python3 analysis/code/analyze_variants.py > analysis/results/variants_run.log
python3 analysis/code/analyze_fibrils.py > analysis/results/fibril_run.log
python3 analysis/code/analyze_structures.py > analysis/results/structure_run.log
python3 analysis/code/analyze_proteomics.py > analysis/results/proteomics_run.log
python3 analysis/code/analyze_gtex.py > analysis/results/gtex_run.log
python3 analysis/code/extract_finngen.py E4_AMYLNAS > analysis/results/finngen_run.log
