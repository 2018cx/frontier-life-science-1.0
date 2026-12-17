from core import *

# Contextualize co-expression using same-data, similarly abundant and variable transcripts.
y = read("*157103*genes*")
m = pd.read_csv(out / "157103_samples.tsv", sep="\t", index_col=0)
m = m[m.case == 1].dropna(subset=["age", "male", "cci"])
z = normalize(y).loc[m.index]
cov = ["age", "male", "cci", "ICU", "Neut", "Mono", "Tcell", "Bcell", "NK", "Cycle"]
g = z.loc[:, (z.std() > 0.1) & (z.mean() > 3)]
d = np.sqrt(
    ((g.mean() - g.AIFM1.mean()) / 0.5) ** 2
    + ((np.log(g.std()) - np.log(g.AIFM1.std())) / 0.2) ** 2
)
null = (
    d.drop(["AIFM1", "PARP1"] + list(set(sum(modules.values(), [])) & set(d.index)))
    .nsmallest(500)
    .index
)
v = g[["PARP1", "AIFM1"] + list(null)].rank().values
design = sm.add_constant(m[cov].rank()).values
v = v - design @ np.linalg.lstsq(design, v, rcond=None)[0]
r = np.corrcoef(v.T)[0, 1:]
print(
    "n",
    len(m),
    "AIFM1",
    r[0],
    "null median",
    np.median(r[1:]),
    "null abs>=abs AIFM1",
    np.sum(abs(r[1:]) >= abs(r[0])),
    "of",
    len(null),
    "null quantiles",
    np.percentile(r[1:], [5, 50, 95]),
)
pd.DataFrame(dict(g=["AIFM1"] + list(null), r=r)).to_csv(
    out / "specificity.tsv", sep="\t", index=False
)
