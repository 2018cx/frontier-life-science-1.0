from core import *

m = (
    pd.read_csv(out / "BAL_samples.tsv", sep="\t")
    .query('gate=="my" and group!="healthy"')
    .sort_values(by="group")
)
features = ["Inflam", "IFN", "AIFM1", "MIF", "Caspase", "IFN_PARPs"]
rows = []
for which in ["all", "stratified"]:
    x = m[["PARP1"] + features].rank()
    strat = which == "stratified"
    x = (x - x.groupby(m.group).transform("mean") if strat else x - x.mean()).to_numpy()
    x = x / np.linalg.norm(x, axis=0)
    r = x[:, 0] @ x[:, 1:]
    perm = np.array(
        [
            a + b
            for a in itertools.permutations(x[:3, 0])
            for b in itertools.permutations(x[3:, 0])
        ]
        if strat
        else list(itertools.permutations(x[:, 0]))
    )
    p = np.mean(abs(perm @ x[:, 1:]) >= abs(r) - 1e-9, axis=0)
    print(which, len(perm))
    rows.extend(
        [
            dict(method=which, g=g, rho=v, p=pr, q=qr)
            for g, v, pr, qr in zip(features, r, p, stats.false_discovery_control(p))
        ]
    )
t = pd.DataFrame(rows)
print(t.round(5).to_string(index=False))
t.to_csv(out / "BAL_associations.tsv", sep="\t", index=False)
# Sensitivity to condition-independent scaling and proliferation.
s = pd.read_csv(out / "cell_samples.tsv", sep="\t", index_col=0)
y = read("*147507*Human*")
diff = []
for j in [1, 2, 5, 6, 7, 16]:
    ix = s.index[s.index.str.match(f"^Series{j}_") & ~s.index.str.contains("Rux")]
    z = y[ix]
    t = s.loc[ix]
    b = ix.str.contains("SARS")
    cm = np.log2(1 + 1e6 * z.loc["PARP1"] / z.sum())
    df = pd.DataFrame(
        dict(P1=t.PARP1, P1_cpm=cm, P1_ref=t.PARP1 - t.Ref, P1_cycle=t.PARP1 - t.Cycle)
    )
    diff.append(df.loc[b].mean() - df.loc[~b].mean())
df = pd.DataFrame(diff, index=[1, 2, 5, 6, 7, 16])
print(df.round(3))
print("mean", df.mean().round(4))
print("P1 LOO", [(df.P1.sum() - i) / 5 for i in df.P1])
df.to_csv(out / "sensitivity.tsv", sep="\t")
# Paired subgroup group-means audit for secondary blood cohort
m = meta(152418)
print(m.groupby("severity").size())
