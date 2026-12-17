from fetch import D, A
import numpy as np, pandas as pd

T = A / "tables"
test = "BRAF NRAS KRAS HRAS RAF1 MAP2K1 MAP2K2 MAPK1 MAPK3 NF1 DUSP4 SPRED1 SPRED2 PTEN RASA1 CBL".split()
for n, ctrl in [("CRISPRko", "NO_"), ("CRISPRa", "CONTROL_")]:
    d = pd.read_csv(D / (n + ".gz"), sep="\t", index_col=0)
    print(n, d[d.index.str.startswith(ctrl)].index[:4])
    g = d.index.str.rsplit("_", n=1).str[0]
    d = d[d.iloc[:, :3].median(axis=1) >= 30]
    c = d.index.str.startswith(ctrl)
    l = np.log2(d + 1)
    l = l - l.median()
    idx = d.index.str.rsplit("_", n=1).str[0]
    u = l.iloc[:, 6:9].to_numpy() - l.iloc[:, 3:6].to_numpy()
    z = pd.DataFrame(u, index=d.index, columns=["rep1", "rep2", "rep3"])
    z["meanLFC"] = z.mean(axis=1)
    z["DMSO_day0"] = l.iloc[:, 3:6].mean(axis=1) - l.iloc[:, :3].mean(axis=1)
    z["drug_day0"] = l.iloc[:, 6:].mean(axis=1) - l.iloc[:, :3].mean(axis=1)
    z.index.name = "guide"
    z["gene"] = idx
    z["n"] = 1
    a = z[~c].groupby("gene").median()
    a["n"] = z[~c].groupby("gene").size()
    a = a[a.n >= 3].sort_values("meanLFC", ascending=False)
    a["rank"] = np.arange(1, len(a) + 1)
    print("genes", len(a), "control/unassigned rows", sum(c))
    print(a.head(8).round(2).to_string())
    print(a.reindex(test).round(2).to_string())
    print(
        "NF1/NRAS/RAF1 guides",
        z[z.gene.isin(["NF1", "NRAS", "RAF1"])].round(2).to_string(),
    )
    z.to_csv(T / (n + "_guides.csv.gz"))
    a.to_csv(T / (n + "_genes.csv.gz"))
