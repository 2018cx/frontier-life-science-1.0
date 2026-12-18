# Reproducible single-cell entry point, downloads metadata then uses validated `exprMatrix.bin` byte ranges.
# File names and byte encoding follow UCSC dataset.json/cbData.js.
import runpy
runpy.run_path("analysis/src/fetch_GSE135893_vectors.py",run_name="__main__")
runpy.run_path("analysis/src/offline_GSE135893.py",run_name="__main__")
runpy.run_path("analysis/src/cell_state_pair.py",run_name="__main__")
