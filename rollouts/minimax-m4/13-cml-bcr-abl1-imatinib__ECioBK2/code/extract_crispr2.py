import sys, time, resource
sys.path.insert(0,'/app/analysis')
import rda_stream as R, numpy as np, pandas as pd
t0=time.time()
d=R.load("/app/analysis/depmap/crispr_22Q2.rda")
obj=list(d.values())[0]
cols=R.df_columns(obj)
g_ct=cols["gene_name"].value; l_ct=cols["depmap_id"].value; cl_ct=cols["cell_line"].value
dep=cols["dependency"].value.astype(np.float32)
g_ids=g_ct.ids; l_ids=l_ct.ids
gene_names=np.array(g_ct.strings, dtype=object)
line_ids=np.array(l_ct.strings, dtype=object)
# unique ids
ug, gidx = np.unique(g_ids, return_inverse=True)
ul, lidx = np.unique(l_ids, return_inverse=True)
M=np.full((len(ug), len(ul)), np.nan, dtype=np.float32)
M[gidx, lidx]=dep
print("matrix", M.shape, "nan frac %.3f"%np.isnan(M).mean(), "peak %.2f GB"%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6))
np.save("/app/analysis/depmap/crispr_wide.npy", M)
pd.DataFrame({"gene":gene_names[ug]}).to_csv("/app/analysis/depmap/crispr_genes.csv",index=False)
pd.DataFrame({"depmap_id":line_ids[ul]}).to_csv("/app/analysis/depmap/crispr_lines.csv",index=False)
print("genes",len(ug),"lines",len(ul),"total %.1fs"%(time.time()-t0))
