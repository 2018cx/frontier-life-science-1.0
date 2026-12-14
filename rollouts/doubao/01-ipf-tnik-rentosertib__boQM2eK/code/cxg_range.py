import warnings; warnings.filterwarnings("ignore")
import cellxgene_census, numpy as np, pandas as pd
DS = "9f222629-9e39-47d0-b83f-e08d610c7479"
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    o = hs.obs.read(
        value_filter='dataset_id == "%s"' % DS,
        column_names=["soma_joinid","cell_type","disease","tissue"]).concat().to_pandas()
    print("whole dataset cells:", len(o), "joinid min/max:", o.soma_joinid.min(), o.soma_joinid.max())
    fib = o[o.cell_type.str.contains("fibro|myofib", case=False, na=False) &
            o.tissue.eq("lung") &
            o.disease.isin(["pulmonary fibrosis","normal"])]
    ids = np.sort(fib.soma_joinid.values)
    print("fibro target cells:", len(ids), "min/max:", ids.min(), ids.max())
    gaps = np.diff(ids)
    print("largest gaps:", np.sort(gaps)[-5:], "median gap:", np.median(gaps))
    # how many total dataset cells inside [min,max]
    inrange = o[(o.soma_joinid >= ids.min()) & (o.soma_joinid <= ids.max())]
    print("dataset cells within target id span:", len(inrange))
