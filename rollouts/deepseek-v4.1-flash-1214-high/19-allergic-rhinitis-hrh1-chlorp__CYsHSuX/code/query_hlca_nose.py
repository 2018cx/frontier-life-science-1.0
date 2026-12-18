import cellxgene_census as cc,pandas as pd,time
D='f72958f5-7f42-4ebb-98da-445b0c6de516'
with cc.open_soma(census_version='2025-11-08') as census:
 d=cc.get_obs(census,'homo_sapiens',value_filter=f'dataset_id == "{D}"',column_names=['soma_joinid','dataset_id','tissue','cell_type','disease','donor_id'])
 print('dataset cells',len(d),flush=True)
 d.to_csv('/app/analysis/hlca_dataset_obs.csv',index=False)
 z=d[(d.tissue.astype(str).str.contains('nose|nasal',case=False,na=False)) | (d.cell_type.astype(str).str.contains('endothelial|capillary|artery|vein',case=False,na=False))]
 print('selected',len(z),z.groupby(['tissue','cell_type']).size().sort_values(ascending=False).head(50).to_string(),flush=True)
 z.to_csv('/app/analysis/hlca_nose_vascular_obs.csv',index=False)
