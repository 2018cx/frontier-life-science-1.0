from get import *
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests
from scipy.ndimage import uniform_filter1d

mz = json.load(open(O / "mz.json"))
key = list(mz)
fac = json.load(open(R / "mw_factors.json"))
data = []
traces = {}
times = []
complete = []
prec = []
for u in fac.values():
    path = R / (u["raw_data"].replace("-", "_") + ".npz")
    q = np.load(path)
    t = q["rt"]
    times.append([len(t), t[-1]])
    complete.append(bool(q["complete"]))
    prec.append(len(q["prec"]))
    g = u["factors"]
    k = "KO" if "KO" in g else "WT"
    tx = "BA" if "BPA" in g else "Veh"
    s = u["local_sample_id"]
    H = q["H"]
    M = q["M"]
    traces[s] = (t, H)
    sm = uniform_filter1d(H, 5, axis=0, mode="constant")
    for j, a in enumerate(key):
        if a.endswith("_iso"):
            continue
        i = np.argmax(sm[:, j])
        window = np.abs(t - t[i]) <= 5
        h = H[window, j]
        peak = sm[i, j]
        mass = np.average(M[window, j], weights=h) if h.sum() > 0 else np.nan
        err = 1e6 * (mass / mz[a] - 1)
        iso = (
            H[window, key.index(a + "_iso")].sum() / h.sum()
            if a + "_iso" in key and h.sum() > 0
            else np.nan
        )
        data.append(
            [
                s,
                tx,
                k,
                a,
                peak,
                t[i],
                err,
                iso,
                sum(h > 0),
                sum(H[:, j] > 0),
                np.trapezoid(H[:, j], t),
                np.trapezoid(H[:, j], t) / np.trapezoid(q["tic"], t),
            ]
        )
x = pd.DataFrame(
    data,
    columns="sample Tx genotype ion peak RT ppm iso hits nonzero area TICnorm".split(),
)
print(
    "complete",
    sum(complete),
    "scans/RT min-max",
    np.min(times, axis=0),
    np.max(times, axis=0),
    "total",
    np.sum(np.array(times)[:, 0]),
    "MS2 recorded",
    sum(prec),
)
x.to_csv(O / "eic.tsv", sep="\t", index=False)
summary = []
for ion, y in x.groupby("ion", sort=False):
    a = y[y.Tx == "BA"]
    b = y[y.Tx == "Veh"]
    summary.append(
        [
            ion,
            mz[ion],
            a.peak.median(),
            b.peak.median(),
            a.RT.median(),
            a.RT.quantile(0.75) - a.RT.quantile(0.25),
            a.ppm.median() if a.ppm.notna().any() else np.nan,
            a.iso.median() if a.iso.notna().any() else np.nan,
            a.hits.median(),
            a.nonzero.median(),
            mannwhitneyu(a.peak, b.peak, method="asymptotic").pvalue,
            mannwhitneyu(a.TICnorm, b.TICnorm, method="asymptotic").pvalue,
        ]
    )
d = pd.DataFrame(
    summary,
    columns="ion mz BA_peak V_peak BA_RT IQR_RT ppm M1ratio hits nonzero MWp areaP".split(),
)
d["pHolm"] = multipletests(d.MWp, method="holm")[1]
print(d.round(6).to_string(index=False))
d.to_csv(O / "eic_summary.tsv", sep="\t", index=False)
for ion in ["parent_H", "parent_Na", "parent_NH4", "thio_H", "thio_2H"]:
    a = x[x.ion == ion]
    print(ion, a.groupby(["genotype", "Tx"]).peak.median().to_dict())
print(
    x[
        (x.ion.isin(["parent_H", "parent_Na", "parent_NH4", "thio_H", "thio_2H"]))
        & (x.Tx == "BA")
    ]
    .pivot(index="sample", columns="ion", values="RT")
    .round(1)
    .to_string()
)
