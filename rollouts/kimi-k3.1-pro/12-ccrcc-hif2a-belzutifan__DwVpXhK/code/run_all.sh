#!/bin/sh
set -eu
cd "$(dirname "$0")"
sha256sum JCI201639.sdval.xlsx JCI204613.sdval.xlsx 7W80.pdb 7w80_map.ccp4 7w80_diff.ccp4
python3 analyze.py > analyze.log
python3 extra_effects.py > extra_effects.log
python3 check_density.py > density.log
python3 make_figure.py
