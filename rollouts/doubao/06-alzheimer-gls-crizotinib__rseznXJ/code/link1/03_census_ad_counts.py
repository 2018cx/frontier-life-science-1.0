import cellxgene_census, pandas as pd
cols = ["soma_joinid","disease","cell_type","donor_id","dataset_id","assay","sex","development_stage","tissue"]
agg={}
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    human = census["census_data"]["homo_sapiens"]
    it = human.obs.read(value_filter="tissue_general == 'brain' and disease == \"Alzheimer's disease\"", column_names=cols)
    n=0
    for tbl in it:
        df = tbl.to_pandas()
        n += len(df)
        g = df.groupby(['dataset_id','cell_type','donor_id']).size()
        for k,v in g.items(): agg[k]=agg.get(k,0)+v
print('AD brain cells:', n)
out = pd.Series(agg).reset_index(); out.columns=['dataset_id','cell_type','donor_id','n_cells']
out.to_csv('/app/analysis/link1/results/census_ad_cellcounts.csv', index=False)
ds = out.groupby('dataset_id').agg(cells=('n_cells','sum'), donors=('donor_id','nunique'), celltypes=('cell_type','nunique'))
print(ds.sort_values('cells',ascending=False))
ast = out[out['cell_type'].str.contains('astro', case=False)]
print('\nastrocyte-bearing AD datasets:')
print(ast.groupby('dataset_id').agg(cells=('n_cells','sum'), donors=('donor_id','nunique')))
