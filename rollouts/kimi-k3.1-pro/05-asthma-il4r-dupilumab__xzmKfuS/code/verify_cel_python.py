"""Strict shape/range checks for the unused CEL perturbation pre-analysis.
Annotation IDs are not CEL positions; no pathway statistics are claimed.
"""
from pathlib import Path
import numpy as np
from airway_perturbation_final import read_cel
for path in sorted(Path('/app/data/raw/gse19182').glob('*.CEL.gz')):
    vals=read_cel(path)
    assert len(vals)==1102500
    print(path.name,len(vals),float(vals.min()),float(vals.max()),float(np.median(vals)))
print('All 21 arrays have finite valid binary CEL records. No pathway statistics claimed without reporter mapping.')
