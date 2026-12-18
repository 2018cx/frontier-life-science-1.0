from pathlib import Path
import gzip
import numpy as np,pandas as pd
from scipy import sparse
from singlecell_final import exact_pair,paired,NAMES,ROOT,OUT,GENES
p=Path('/app/analysis/singlecell_final.py')
s=p.read_text()
s=s.replace('raw_barcodes=len(barcodes),cells=len(obs)','raw_barcodes=len(barcodes),columns_from_source=mat.shape[1],cells=len(obs)')
s=s.replace('p=pd.DataFrame(rows);p20=p[p.n_cells>=20].copy()','p=pd.DataFrame(rows);p20=p[p.n_cells>=20].copy()\n    assert (p.groupby("new_ID").n_cells.sum().reindex(obs.groupby("new_ID").size()).fillna(0)==obs.groupby("new_ID").size()).all()')
s=s.replace('    comp.to_csv(OUT/\'singlecell_cell_composition.csv\',index=False)','    comp.to_csv(OUT/\'singlecell_cell_composition_full.csv\',index=False)')
Path('/app/analysis/singlecell_verified.py').write_text(s)
