from intervals import *
import pandas as pd, numpy as np, hashlib, io

name = "AvanaRawReadcounts.csv"
guide = "AvanaGuideMap.csv"
p = D / "guide-test" if (D / "guide-test").exists() else D / guide
assert hashlib.md5(p.read_bytes()).hexdigest() == raw[guide]["computed_md5"]
g = pd.read_csv(p, low_memory=False)
keys = np.sort(g.sgRNA.unique())
print(len(keys))
ranks = dict(zip(keys, range(len(keys))))
g = (
    g[g.UsedByChronos & (g.nAlignments == 1)]
    .drop_duplicates("sgRNA")
    .set_index("sgRNA")
)
g["symbol"] = g.Gene.str.split().str[0]
selected = "BRAF NRAS RAF1 MAP2K1 MAP2K2 MAPK1 MAPK3 RHEB PSMB5 RPA3 RPL8 PCNA".split()
target = g[g.symbol.isin(selected)]
print(target.symbol.value_counts())
header = chunk(name, 0, 100000).splitlines()[0]
size = raw[name]["size"]
K = [0]
V = [len(header) + 1]
for i in range(75000000, size, 75000000):
    data = chunk(name, i, 44000).splitlines()
    key = data[1][:20].decode()
    K.append(np.searchsorted(keys, key))
    V.append(i + len(data[0]) + 1)
K.append(len(keys))
V.append(size)
print(list(zip(K, np.round(np.array(V) / 1e6, 3))))


def search(key):
    rank = ranks[key]
    guess = int(np.interp(rank, K, V))
    result = {}
    for it in range(5):
        w = [250000, 150000, 250000, 500000, 900000][it]
        start = max(len(header) + 2, guess - w // 2)
        data = chunk(name, start, w).splitlines()
        pos = start + 1 + len(data[0])
        for line in data[1:-1]:
            result[line[:20].decode()] = line
        if key in result:
            return result
        k0 = data[1][:20].decode()
        rr = np.searchsorted(keys, k0)
        guess = int(pos + (rank - rr) * size / len(keys))
    raise ValueError(key)


res = {}
for x in parallel(search, target.index, 8):
    res.update(x)
# Additional background controls from a fixed early block and neighboring rows, independent of fitness
for x in parallel(
    lambda i: chunk(name, i, 500000).splitlines()[1:-1],
    range(100000, 10100000, 500000),
    6,
):
    for row in x:
        res[row[:20].decode()] = row
print("total", len(res))
Data = pd.read_csv(
    io.BytesIO(b"\n".join([header] + [res[k] for k in sorted(res)])), index_col=0
)
assert set(target.index) <= set(Data.index)
print(Data.shape, Data.isna().sum().sum())
Data.to_csv(A / "tables/avana_counts.csv.gz")
g.loc[g.index.intersection(Data.index)].to_csv(A / "tables/guides.csv")
