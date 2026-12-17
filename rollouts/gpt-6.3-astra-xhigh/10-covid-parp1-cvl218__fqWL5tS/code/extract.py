from archs import *
import pandas as pd, gzip, csv

wanted = set()
for id in [147955, 147956, 147957, 147958]:
    for l in csv.reader(
        gzip.open(f"raw/GSE{id}_series_matrix.txt.gz", "rt"), delimiter="\t"
    ):
        if len(l) > 0 and l[0] == "!Sample_geo_accession":
            wanted.update(l[1:])
            break
with h5py.File(RangeFile(), "r") as f:
    d = f["meta/samples/geo_accession"]
    for i in [
        0,
        100000,
        200000,
        300000,
        400000,
        500000,
        600000,
        700000,
        800000,
        900000,
        997514,
    ]:
        print(i, d[i], flush=True)
    ids = d.asstr()[496000:510000]
    ix = [j + 496000 for j, x in enumerate(ids) if x in wanted]
    print("found", len(ix), ix[:3], ix[-3:], sorted(wanted - set(ids)), flush=True)
    assert ix
    expr = f["data/expression"]
    genes = f["meta/genes/symbol"].asstr()[:]
    print("genes", len(genes), genes[:5], flush=True)
    names = d.asstr()[ix]
    assert len(ix) == len(wanted) and ix == list(range(ix[0], ix[-1] + 1))
from multiprocessing import Pool


def getblock(k):
    for j in range(3):
        try:
            with h5py.File(RangeFile(), "r") as f:
                z = f["data/expression"][k : k + 2000, ix[0] : ix[-1] + 1]
                print("read", k, z.shape, flush=True)
                return z
        except Exception as e:
            if j == 2:
                raise
            print(k, str(e)[:95], flush=True)


with Pool(6) as pool:
    vs = pool.map(getblock, range(0, len(genes), 2000))
data = pd.DataFrame(np.vstack(vs), columns=names, index=genes)
print(data.sum().to_string())
data.to_csv("raw/mouse_archs4_counts.tsv.gz", sep="\t")
