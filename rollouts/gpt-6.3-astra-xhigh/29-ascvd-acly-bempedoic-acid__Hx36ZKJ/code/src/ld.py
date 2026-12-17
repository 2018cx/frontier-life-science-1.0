from harmonize import *
from scipy.stats import chi2

x = pd.read_table(O / "ACLY.tsv").query("dist<=300000").set_index("rs", drop=False)
panel = pd.read_table(R / "panel.txt")
samples = (
    next(l for l in open(R / "kg.header") if l.startswith("#CHROM"))
    .strip()
    .split("\t")[9:]
)
idx = [
    i
    for i, s in enumerate(samples)
    if s in set(panel[panel.super_pop == "EUR"]["sample"])
]
print("EUR", len(idx))
gt = {}
q = {int(r.b37): r for r in x.itertuples()}
for line in gzip.open(R / "kg.txt.gz", "rt"):
    col = line.rstrip().split("\t", 9)
    p = int(col[1])
    if p not in q:
        continue
    r = q[p]
    if set([r.ref, r.alt]) != set(col[3:5]):
        continue
    dosage = np.frombuffer(col[9].encode(), dtype="u1")[::2].reshape(-1, 2)[idx] - 48
    assert dosage.max() <= 1
    if r.alt == col[3]:
        dosage = 1 - dosage
    if abs(dosage.mean() - r.af) < 0.10 and dosage.std() > 0:
        gt[r.rs] = dosage.sum(1)
gt = pd.DataFrame(gt)
g = x.loc[gt.columns]
g = g[(g.dist <= 100000) & ~g.pal].copy()
print("reference n", len(g))
s = ["rs13412", "rs12952040", "rs41283425", "rs729636"]
print("Pearson dosage r", gt[s].corr().round(5))
print("r2", (gt[s].corr() ** 2).round(5))
g["Fl"] = g.z**2
# summarize outcome harmonization and pruning only by exposure/LD, never by outcome strength
for i in ["rs13412", "rs12952040", "rs41283425"]:
    r = g.loc[i]
    print(
        i,
        "CAD OR per ALT, CI",
        np.exp([r.c, r.c - 1.96 * r.sc, r.c + 1.96 * r.sc]),
        "Finn:",
        np.exp([r.f, r.f - 1.96 * r.sf, r.f + 1.96 * r.sf]),
    )
for a, b in [
    ("rs13412", "rs12952040"),
    ("rs13412", "rs41283425"),
    ("rs13412", "rs729636"),
]:
    r = gt[a].corr(gt[b])
    print(
        "conditional on",
        a,
        b,
        "LDL z, CAD z",
        [(z[b] - r * z[a]) / np.sqrt(1 - r * r) for z in [g.z, g.c / g.sc]],
    )


def fit(a, b, se, r):
    w = np.linalg.inv(r * np.outer(se, se))
    den = a @ w @ a
    theta = (a @ w @ b) / den
    err = den**-0.5
    q = (b - a * theta) @ w @ (b - a * theta)
    return np.array(
        [
            theta,
            err,
            theta - 1.96 * err,
            theta + 1.96 * err,
            2 * norm.sf(abs(theta / err)),
            q,
            chi2.sf(q, len(a) - 1),
        ]
    )


def estimates(u, r):
    for a, b in [("x", "c"), ("n", "f")]:
        kk = np.isfinite(u[b]) & np.isfinite(u[a])
        v = u[kk]
        if len(v) == 0:
            continue
        print(
            a,
            b,
            "k",
            len(v),
            "theta,se,lo,hi,p,Q,pQ",
            fit(v[a].values, v[b].values, v["s" + b].values, r[kk][:, kk]).round(5),
        )
        if len(v) > 1 and len(v) <= 8:
            print(
                "drop one slopes",
                [
                    (
                        s,
                        round(
                            fit(
                                v.loc[v.index != s, a].values,
                                v.loc[v.index != s, b].values,
                                v.loc[v.index != s, "s" + b].values,
                                r[kk][:, kk][v.index != s][:, v.index != s],
                            )[0],
                            4,
                        ),
                    )
                    for s in v.index
                ],
            )


for threshold, r2 in [
    (5e-8, 0.1),
    (1e-5, 0.1),
    (0.001, 0.1),
    (0.001, 0.01),
    (0.001, 0.3),
]:
    keep = []
    sub = g[g.px < threshold].sort_values("px")
    corr = gt[sub.index].corr()
    for j in sub.index:
        if not keep or (corr.loc[keep, j] ** 2).max() < r2:
            keep.append(j)
    k = g.loc[keep]
    rr = corr.loc[keep, keep].values
    print(
        "LDL p <",
        threshold,
        "r2 <",
        r2,
        "of",
        len(sub),
        "selected",
        keep,
        "minF",
        k.Fl.min(),
        "max_r2",
        ((rr - np.eye(len(k))) ** 2).max(),
    )
    estimates(k, rr)
    if (threshold, r2) == (0.001, 0.1):
        k.to_csv(O / "clump.tsv", sep="\t", index=False)
        print(
            k[
                [
                    "rs",
                    "b37",
                    "ref",
                    "alt",
                    "x",
                    "sx",
                    "px",
                    "n",
                    "c",
                    "sc",
                    "pc",
                    "f",
                    "sf",
                    "pf",
                ]
            ].to_string(index=False)
        )
ct = []
for gene in regions:
    if gene == "ACLY":
        continue
    t = pd.read_table(O / (gene + ".tsv")).query("dist<=100000 and not pal")
    ct.append(t.loc[t.z.abs().idxmax()])
ct = pd.DataFrame(ct).set_index("rs")
print("controls")
estimates(ct, np.eye(len(ct)))
print(
    "project based on controls",
    g.loc[s, "x"]
    * fit(ct.x.values, ct.c.values, ct.sc.values, np.eye(len(ct)))[0]
    / g.loc[s, "sc"],
)
gt.to_csv(O / "LDdosage.tsv.gz", sep="\t", index=False)
