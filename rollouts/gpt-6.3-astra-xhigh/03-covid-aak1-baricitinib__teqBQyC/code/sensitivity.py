import numpy as np, pandas as pd, os
from pathlib import Path
from scipy.stats import ttest_ind, ttest_1samp
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

os.chdir(Path(__file__).resolve().parent)
d = pd.read_csv("raw/GSE197962_sgRNA_counts.txt.gz", sep="\t")
neg = d.Gene.eq("NonTargetControl")
target = d.Gene.eq("AAK1")
pos = d.Gene.eq("ACE2")
x = d.iloc[:, 2:7]
y = d.iloc[:, 7:9]
i = d.iloc[:, 9:]
guide_mean = lambda z: np.log2(z + 1).mean(1)
print("NTC vs other medians", d.groupby(neg).median(numeric_only=True).to_string())
print("AAK1 rows", d[target].iloc[:, 2:].to_string(index=False))
print("ACE2 rows", d[pos].iloc[:, 2:].to_string(index=False))
for name, z in [
    ("mean log", guide_mean(x) - guide_mean(y)),
    ("log mean", np.log2(x.mean(1) + 1) - np.log2(y.mean(1) + 1)),
    (
        "log normalized means",
        np.log2(
            (x + 1).div((x[neg] + 1).median()).mean(1)
            / (y + 1).div((y[neg] + 1).median()).mean(1)
        ),
    ),
    ("baseline vs input", guide_mean(y) - guide_mean(i)),
]:
    z -= z[neg].median()
    print(
        name,
        "AAK1",
        z[target].round(3).tolist(),
        "median",
        round(z[target].median(), 3),
        "ACE2",
        round(z[pos].median(), 3),
        "AAK1 both references >=10",
        z[target & (y.min(1) >= 10)].round(3).tolist(),
    )
# independent transcript check. Human-only size factors; fit fixed time effects and pooled within-time exposure.
d = pd.read_csv("raw/GSE207981_raw_counts_table.txt.gz", sep="\t")
host = d.loc[d.Genome == "Homo Sapiens"].set_index("Gene_Symbol").iloc[:, 2:]
viral = d.loc[d.Genome == "SARS-CoV2"].iloc[:, 3:].sum(0)
core = host.loc[(host > 0).all(axis=1)]
sf = core.div(np.exp(np.log(core).mean(1)), axis=0).median(0)
samples = sf.index.str.split("_", expand=True).to_frame(index=False)
samples.columns = ["time", "group", "rep"]
samples.index = sf.index
samples["size_factor"] = sf
samples["infected"] = (samples.group != "Mock").astype(int)
samples["viral"] = viral
samples["AAK1_raw"] = host.loc["AAK1"]
samples["log2norm"] = np.log2(samples.AAK1_raw / sf)
print("host reference genes", len(core))
print(
    samples.groupby("infected").agg(
        {"AAK1_raw": ["min", "max"], "viral": ["min", "median", "max"]}
    )
)
print(
    "within time mean log2",
    samples.groupby(["time", "group"]).log2norm.mean().unstack().round(3),
)
fit = smf.ols("log2norm ~ C(time) + infected", data=samples).fit(
    cov_type="HC3", use_t=True
)
print(
    "infected vs mock, time adjusted",
    fit.params.infected,
    "95% CI",
    fit.conf_int().loc["infected"].tolist(),
    "p",
    fit.pvalues.infected,
)
samples.to_csv("tables/expression.tsv", sep="\t")
