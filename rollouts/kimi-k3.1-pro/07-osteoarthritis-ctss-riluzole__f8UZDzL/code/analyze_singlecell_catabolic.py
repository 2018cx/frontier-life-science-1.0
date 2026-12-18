"""Driver for the executed donor-level tests."""
from pathlib import Path
import runpy
runpy.run_path("/app/analysis/analyze_singlecell_clean.py")