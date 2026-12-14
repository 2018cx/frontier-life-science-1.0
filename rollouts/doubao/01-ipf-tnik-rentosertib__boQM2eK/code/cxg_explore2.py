import cellxgene_census, pandas as pd
pd.set_option("display.width", 200)
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(value_filter='tissue == "lung"',
        column_names=["soma_joinid","cell_type","disease","dataset_id","donor_id","assay"]).concat().to_pandas()
    fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False)].copy()
    g = fib.groupby(["dataset_id","disease"], observed=True).agg(n=("soma_joinid","size"), donors=("donor_id","nunique")).reset_index()
    print(g[g.n>0].to_string(index=False))
    print("\nPF datasets:", g[(g.disease=="pulmonary fibrosis") & (g.n>0)].to_string(index=False))
