import cellxgene_census, pandas as pd
DS = "5f863718-02a6-46cb-83e7-52be988b915b"
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(value_filter=f'dataset_id == "{DS}"',
                   column_names=["soma_joinid","cell_type","disease","donor_id"]).concat().to_pandas()
    print("rows in dataset:", len(o))
    print(o.dtypes)
    print("diseases:", o.disease.value_counts().head(12).to_dict())
    fib = o[o.cell_type.str.contains("fibro|myofib|smooth muscle", case=False, na=False)]
    print("fibro-lineage cells:", len(fib))
    print(fib.cell_type.value_counts().to_dict())
    print(fib.groupby(["cell_type","disease"]).size().head(30))
