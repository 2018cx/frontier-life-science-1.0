import warnings,sys,time; warnings.filterwarnings("ignore")
import cellxgene_census
layer = sys.argv[1]
with cellxgene_census.open_soma(census_version="2025-11-08") as census:
    hs = census["census_data"]["homo_sapiens"]
    var = hs.ms["RNA"].var.read(value_filter='feature_name == "TNIK"',
        column_names=["soma_joinid","feature_name"]).concat().to_pandas()
    col = int(var.soma_joinid.iloc[0])
    t=time.time()
    a = hs.ms["RNA"].X[layer].read(coords=(slice(140895368, 140897368), [col])).coos().concat().to_scipy()
    print(f"{layer}: 2000-row slice OK in {time.time()-t:.1f}s nnz={a.nnz}", flush=True)
