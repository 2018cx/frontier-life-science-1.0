#!/bin/sh
python /app/data/download_data.py
python /app/analysis/depmap_analysis.py
sh /app/analysis/checksums.sh
