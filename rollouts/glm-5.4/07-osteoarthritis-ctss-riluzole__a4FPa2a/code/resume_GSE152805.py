import scanpy as sc,numpy as np,pandas as pd,harmonypy,statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
import os
os.makedirs('/app/analysis/GSE152805',exist_ok=True)
a=sc.read_h5ad('/app/analysis/GSE152805/all_cells_precluster.h5ad')
a.obs['sample']=(a.obs.patient.astype(str)+'_'+a.obs.region.astype(str)).astype(str)
a.obs_names_make_unique()
print('CORRECTED BATCHES',a.obs.groupby('sample',observed=True).size().to_dict(),flush=True)
ho=harmonypy.run_harmony(a.obsm['X_pca'],a.obs,'sample',random_state=29)
Z=np.asarray(ho.Z_corr);a.obsm['X_pca_harmony']=Z.T if Z.shape[0]==40 else Z
print('CORRECTED HARMONY',a.obsm['X_pca_harmony'].shape,flush=True)
a.write('/app/analysis/GSE152805/all_cells_precluster_corrected.h5ad',compression='gzip')
sc.settings.figdir='/app/analysis/GSE152805'
# Continue with the validated downstream portion of the original script.
source=open('/app/analysis/cartilage_GSE152805.py').read();rest=source[source.index('sc.pp.neighbors(a,'):]
exec(rest)
