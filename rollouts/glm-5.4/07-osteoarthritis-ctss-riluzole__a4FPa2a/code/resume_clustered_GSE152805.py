import scanpy as sc,numpy as np,pandas as pd,harmonypy,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import os
os.makedirs('/app/analysis/GSE152805',exist_ok=True)
a=sc.read_h5ad('/app/analysis/GSE152805/all_cells_clustered.h5ad')
sc.settings.figdir='/app/analysis/GSE152805'
source=open('/app/analysis/cartilage_GSE152805.py').read();rest=source[source.index("markers=['PTPRC'"):]
exec(rest)
