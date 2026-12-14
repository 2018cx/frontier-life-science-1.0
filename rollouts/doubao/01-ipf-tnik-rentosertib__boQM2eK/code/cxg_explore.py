import cellxgene_census, pandas as pd
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(value_filter='tissue == "lung"',
        column_names=["soma_joinid","cell_type","disease","dataset_id","donor_id","assay"]).concat().to_pandas()
    print("lung cells:", len(o))
    fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False)]
    print("fibro-lineage lung cells:", len(fib))
    print(fib.groupby(["dataset_id","disease"]).size().to_string())
    print("\ndonors per dataset/disease:")
    print(fib.groupby(["dataset_id","disease"]).donor_id.nunique().to_string())
    print("\ncell types:")
    print(fib.cell_type.value_counts().to_string())
