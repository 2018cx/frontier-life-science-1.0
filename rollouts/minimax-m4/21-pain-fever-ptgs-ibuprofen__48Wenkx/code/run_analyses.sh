#!/bin/sh
set -eu
python3 analysis/scripts/analyze_structures.py > analysis/out/log_analyze_structures.txt
python3 analysis/scripts/parse_structure_validation.py > analysis/out/log_structure_validation.txt
python3 analysis/scripts/analyze_gse155517.py > analysis/out/log_gse155517.txt
python3 analysis/scripts/analyze_gse231460.py > analysis/out/log_gse231460.txt
python3 analysis/scripts/analyze_gse34673.py > analysis/out/log_gse34673.txt
python3 analysis/scripts/analyze_gse131404.py > analysis/out/log_gse131404.txt
python3 analysis/scripts/analyze_gse155676.py > analysis/out/log_gse155676.txt
python3 analysis/scripts/analyze_gse168243.py > analysis/out/log_gse168243.txt
python3 analysis/scripts/analyze_gse197547.py > analysis/out/log_gse197547.txt
python3 analysis/scripts/analyze_gse199231.py > analysis/out/log_gse199231.txt
python3 analysis/scripts/analyze_gse120596.py > analysis/out/log_gse120596.txt
python3 analysis/scripts/analyze_gse268606.py > analysis/out/log_gse268606.txt
python3 analysis/scripts/audit_pubchem_assay_sources.py > analysis/out/log_pubchem_source_audit.txt
