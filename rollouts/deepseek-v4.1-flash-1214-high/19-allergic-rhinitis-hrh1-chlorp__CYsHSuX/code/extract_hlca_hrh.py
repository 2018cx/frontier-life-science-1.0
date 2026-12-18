import cellxgene_census as cc,pandas as pd,numpy as np
meta=pd.read_csv('/app/analysis/hlca_dataset_obs.csv')
z=meta[(meta.tissue=='nose') & meta.cell_type.astype(str).str.contains('endothelial cell|capillary endothelial|vein endothelial',case=False,na=False)].copy()
coords=z.soma_joinid.astype('int64').to_numpy()
with cc.open_soma(census_version='2025-11-08') as census:
 a=cc.get_anndata(census,'homo_sapiens',X_name='raw',obs_coords=coords,var_value_filter="feature_name in ['HRH1','HRH2','HRH3','HRH4']",obs_column_names=['soma_joinid','cell_type','tissue','disease','donor_id','raw_sum','nnz'],var_column_names=['feature_name'])
print(a);print(pd.crosstab(a.obs.cell_type,a.obs.disease))
X=np.asarray(a.X.toarray())
for i,g in enumerate(a.var.feature_name):
 vals=X[:,i]; cp=1e4*vals/a.obs.raw_sum.values
 for ct in sorted(a.obs.cell_type.unique()):
  q=a.obs.cell_type.values==ct
  print(g,ct,'n',q.sum(),'det',int((vals[q]>0).sum()),'det%',round((vals[q]>0).mean()*100,2),'mean_cpt10k',round(cp[q].mean(),4))
# save cell-level
out=a.obs.copy()
for i,g in enumerate(a.var.feature_name):
 out[g+'_count']=X[:,i];out[g+'_cpt10k']=1e4*X[:,i]/out.raw_sum.values
out.to_csv('/app/analysis/hlca_nose_endothelial_histamine_receptors.csv',index=False)
