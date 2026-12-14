import cellxgene_census, pandas as pd, tiledbsoma, gc
cfg = {"soma.init_buffer_bytes": 16*1024*1024,
       "sm.memory_budget": 536870912, "sm.memory_budget.var.group_size": 100000}
ctx = tiledbsoma.SOMATileDBContext(tiledb_config=cfg)
agg={}
with cellxgene_census.open_soma(census_version="2025-11-08", context=ctx) as census:
    human = census["census_data"]["homo_sapiens"]
    it = human.obs.read(value_filter="tissue_general == 'brain' and disease == \"Alzheimer's disease\"",
                        column_names=["dataset_id","cell_type","donor_id"])
    for tbl in it:
        df = tbl.to_pandas()
        g = df.groupby(['dataset_id','cell_type','donor_id']).size()
        for k,v in g.items(): agg[k]=agg.get(k,0)+int(v)
        del df, g; gc.collect()
out = pd.Series(agg).reset_index(); out.columns=['dataset_id','cell_type','donor_id','n_cells']
out.to_csv('/app/analysis/link1/results/census_ad_cellcounts.csv', index=False)
print('AD cells total:', out['n_cells'].sum())
ds = out.groupby('dataset_id').agg(cells=('n_cells','sum'), donors=('donor_id','nunique'))
print(ds.sort_values('cells',ascending=False).head(15))
ast = out[out['cell_type'].str.contains('astro',case=False)]
print('\nastrocyte datasets:')
print(ast.groupby('dataset_id').agg(cells=('n_cells','sum'), donors=('donor_id','nunique')))
