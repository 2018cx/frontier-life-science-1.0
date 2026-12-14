import cellxgene_census, pandas as pd
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(value_filter='disease == "pulmonary fibrosis"',
                   column_names=["soma_joinid","cell_type","disease","dataset_id","tissue","donor_id"]).concat().to_pandas()
    print("PF cells:", len(o))
    if len(o):
        print("datasets:", o.dataset_id.value_counts().head(10).to_dict())
        print("tissues:", o.tissue.value_counts().head(6).to_dict())
        fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False)]
        print("fibro-lineage PF cells:", len(fib))
        print(fib.cell_type.value_counts().to_dict())
