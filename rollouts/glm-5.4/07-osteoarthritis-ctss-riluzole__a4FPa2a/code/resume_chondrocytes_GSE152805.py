import scanpy as sc,numpy as np,pandas as pd,harmonypy,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import os
os.makedirs('/app/analysis/GSE152805',exist_ok=True)
a=sc.read_h5ad('/app/analysis/GSE152805/all_cells_clustered.h5ad')
chondro_ids=['4','9','10','11','12','14','15','16']
a.obs['lineage']='other';a.obs.loc[a.obs.leiden.astype(str).isin(chondro_ids),'lineage']='chondrocyte'
sc.settings.figdir='/app/analysis/GSE152805'
source=open('/app/analysis/cartilage_GSE152805.py').read();rest=source[source.index('# Rebuild chondrocyte object'):]
exec(rest)
