import cellxgene_census, pandas as pd, numpy as np
DS = "5f863718-02a6-46cb-83e7-52be988b915b"
cts = ["myofibroblast cell", "fibroblast", "alveolar adventitial fibroblast",
       "alveolar type 1 fibroblast cell", "bronchus fibroblast of lung", "smooth muscle cell"]
with cellxgene_census.open_soma(census_version="stable") as census:
    hs = census["census_data"]["homo_sapiens"]
    obs = hs.obs
    q = ('dataset_id == "%s" and cell_type in %s and disease in ["pulmonary fibrosis","normal"]'
         % (DS, str(cts).replace("'", '"')))
    print("obs filter:", q)
    o = obs.read(value_filter=q, column_names=["soma_joinid","cell_type","disease","donor_id","assay"]).concat().to_pandas()
    print("cells selected:", len(o))
    print(o.groupby(["cell_type","disease"]).size())
    var = hs.ms["RNA"].var.read(value_filter='feature_name == "TNIK"', column_names=["soma_joinid","feature_name","feature_id"]).concat().to_pandas()
    print(var)
    tnik_joinid = int(var.soma_joinid.iloc[0])
    ids = o.soma_joinid.values
    X = hs.ms["RNA"].X["normalized"]
    # read sparse rows in chunks
    import scipy.sparse as sp
    chunks = []
    step = 20000
    for i in range(0, len(ids), step):
        sel = np.sort(ids[i:i+step])
        arr = X.read(coords=(sel, [tnik_joinid])).coos().concat()
        chunks.append(arr.to_scipy())
    M = sp.vstack(chunks).tocsr()
    # map back: rows are ordered by sorted ids; build dict
    expr = pd.Series(np.asarray(M.todense()).ravel()[:len(ids)], index=ids)
    o["TNIK_norm"] = o.soma_joinid.map(expr)
    o.to_csv("cxg_tnik_fibroblasts.csv", index=False)
    summ = o.groupby(["cell_type","disease"]).TNIK_norm.agg(["count","mean","median", lambda x: (x>0).mean()])
    summ.columns = ["n_cells","mean_lognorm","median","pct_expressing"]
    print(summ.round(4).to_string())
    summ.to_csv("cxg_tnik_summary.csv")
