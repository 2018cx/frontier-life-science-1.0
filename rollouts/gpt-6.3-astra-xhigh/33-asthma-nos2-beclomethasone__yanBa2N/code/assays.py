from geo import *
import pandas as pd, numpy as np, json
from scipy.optimize import least_squares
from rdkit import Chem

out = base / "tables"
d = pd.read_csv(raw / "AID720691.csv")
print(d[["cid", "key"]].drop_duplicates())
print(
    "requested without curves",
    set([20469, 21700, 62965, 9934186, 5743, 5754, 2244, 2519, 1983, 444036])
    - set(d.cid),
)


def pred(p, x):
    l, h, ec, slope = p
    return l + (h - l) / (1 + 10 ** ((ec - np.log10(x)) * slope))


def fit(a):
    if a.signal.max() - a.signal.min() < 40:
        return [np.nan] * 4
    x = a.nM.values
    y = a.signal.values
    r = least_squares(
        lambda p: pred(p, x) - y,
        [0, 95, 1, 1],
        bounds=([-25, 40, -3, 0.2], [30, 150, 6, 4]),
        loss="soft_l1",
        f_scale=5,
    )
    l, h, e, b = r.x
    return [l, h, 10**e, b]


z = []
for (cid, sid, rep), g in d[d.readout == "Ratio"].groupby(["cid", "sid", "rep"]):
    z.append(
        [
            cid,
            sid,
            rep,
            len(g),
            g.signal.min(),
            g.signal.max(),
            float(g.loc[g.nM.between(120, 130), "signal"].mean()),
            *fit(g),
            fit(g[g.nM < 1000])[2],
        ]
    )
t = pd.DataFrame(
    z,
    columns="cid sid rep points min max at125nM bottom top EC50_nM hill EC50cut_nM".split(),
)
t.to_csv(out / "gr_fits.tsv", sep="\t", index=False)
print(t[t.cid.isin([20469, 21700, 5743])].round(3).to_string(index=False))
print(
    t.groupby("cid")
    .agg(
        {
            "points": ["size", "min", "max"],
            "EC50_nM": ["median", "min", "max"],
            "at125nM": "median",
            "max": "max",
            "min": "min",
        }
    )
    .round(3)
)
print(
    "median readouts 125 nM",
    d[d.nM.between(120, 130)].groupby(["cid", "readout"]).signal.median().unstack(),
)
