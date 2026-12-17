from get import *
from scipy.stats import t, mannwhitneyu
from statsmodels.stats.multitest import multipletests
import pandas as pd, numpy as np, itertools

j = json.load(open(R / "mw_data.json"))
x = pd.DataFrame({v["metabolite_name"]: v["DATA"] for v in j.values()}).astype(float)
assert x.notna().all().all() and x.min().min() > 0
meta = (
    pd.DataFrame(json.load(open(R / "mw_factors.json")).values())
    .set_index("local_sample_id")
    .loc[x.index]
)
ko = meta.factors.str.contains("KO")
trt = meta.factors.str.endswith("BPA")
print(
    "matrix",
    x.shape,
    "sample types",
    meta.sample_source.unique(),
    meta.factors.value_counts(),
)
print("treatment", json.load(open(R / "mw_methods.json"))["TREATMENT"])
cl = x.columns.str.split().str[0]
print("classes", cl.value_counts())
out = []


def exact(a, b):
    v = np.r_[a, b]
    idx = np.array(list(itertools.combinations(range(len(v)), len(a))))
    left = v[idx].sum(axis=1)
    return np.mean(
        np.abs(left / len(a) - (v.sum() - left) / len(b))
        >= np.abs(a.mean() - b.mean()) - 1e-10
    )


for mode, y in [
    ("meanlog", np.log2(x).T.groupby(cl).mean().T),
    ("logsum", np.log2(x.T.groupby(cl).sum().T)),
]:
    if mode == "meanlog":
        y.assign(ko=ko, trt=trt).to_csv(O / "mouse.tsv", sep="\t")
    for a, v in y.items():
        groups = [v[idx].values for idx in [~ko & ~trt, ~ko & trt, ko & ~trt, ko & trt]]
        mu = np.array([p.mean() for p in groups])
        var = np.array([p.var(ddof=1) / len(p) for p in groups])
        n = np.array([len(p) for p in groups])
        for c, contrast in [
            ("WT", [-1, 1, 0, 0]),
            ("KO", [0, 0, -1, 1]),
            ("interaction", [1, -1, -1, 1]),
        ]:
            u = np.abs(contrast) * var
            df = sum(u) ** 2 / sum(u * u / (n - 1))
            d = mu @ contrast
            se = sum(u) ** 0.5
            ci = d + t.ppf([0.025, 0.975], df) * se
            pair = groups[:2] if c == "WT" else groups[2:]
            p = exact(*pair) if c != "interaction" else 2 * t.sf(abs(d / se), df)
            out.append([mode, a, c, d, 2**d, *2**ci, p])
a = pd.DataFrame(out, columns="method lipid contrast log2fc fold lo hi p".split())
a["Holm12"] = a.groupby("method").p.transform(
    lambda p: multipletests(p, method="holm")[1]
)
print(a.round(6).to_string(index=False))
a.to_csv(O / "mouse_stats.tsv", sep="\t", index=False)
