from fetch import D, A
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, spearmanr

T = A / "tables"
m = pd.read_csv(D / "Model.csv").set_index("ModelID")
dna = (
    pd.read_csv(D / "OmicsDefaultModelProfiles.csv")
    .query('ProfileType=="dna"')
    .set_index("ModelID")
)
calls = pd.read_csv(T / "mutcalls.csv")
# restrict to models represented in the mutation release (IDs, not curated labels)
profiled = pd.read_csv(
    D / "OmicsSomaticMutations.csv", usecols=["ModelID"]
).ModelID.unique()
m = m[m.index.isin(dna.index) & m.index.isin(profiled)].copy()
m["dna"] = dna.ProfileID
b = calls[calls.HugoSymbol == "BRAF"]
n = calls[calls.HugoSymbol == "NRAS"]
m["genotype"] = np.select(
    [m.index.isin(b[b.ProteinChange == "p.V600E"].ModelID), m.index.isin(b.ModelID)],
    ["E", "other"],
    "WT",
)
m["Nhot"] = m.index.isin(
    n[n.ProteinChange.str.match(r"p\.(G12|G13|Q61)", na=False)].ModelID
)
m["mel"] = m.OncotreeCode.isin(["MEL", "SKCM"]) & m.OncotreeLineage.eq("Skin")
m["group"] = np.where(
    m.genotype == "WT", np.where(m.Nhot, "Nhot", "neither"), m.genotype
)
m = m[
    [
        "StrippedCellLineName",
        "PatientID",
        "genotype",
        "group",
        "mel",
        "OncotreeCode",
        "Nhot",
        "dna",
    ]
]
m.to_csv(T / "models.csv")


def donor(df):
    return df.groupby(["PatientID", "genotype"]).mean(numeric_only=True).reset_index()


def contrast(df, col, show=True):
    d = donor(df)
    a, b = [d.loc[d.genotype == x, col].dropna().values for x in ["E", "WT"]]
    rng = np.random.default_rng(510)
    bs = lambda z: np.mean(rng.choice(z, size=(10000, len(z))), axis=1)
    if not (len(a) and len(b)):
        print(col, len(a), len(b), "insufficient")
        return
    out = [
        len(a),
        len(b),
        *np.round(
            [
                a.mean(),
                b.mean(),
                np.median(a),
                np.median(b),
                a.mean() - b.mean(),
                *np.quantile(bs(a) - bs(b), [0.025, 0.975]),
            ],
            4,
        ),
        mannwhitneyu(a, b, alternative="two-sided").pvalue,
    ]
    if show:
        print(col, " ".join(f"{v:.5g}" for v in out))
    return out


if __name__ == "__main__":
    print(m[m.mel].groupby(["OncotreeCode", "group"]).size())
    print(
        m[m.mel & m.index.isin(b.ModelID)]
        .join(b.set_index("ModelID")[["ProteinChange", "DP", "AltCount"]])
        .groupby("genotype")
        .agg({"DP": ["min", "median"], "AltCount": ["min", "median"]})
    )
    print("Nhot+E", m[m.mel & (m.genotype == "E")].Nhot.sum())
    print(
        "same patient different genotypes",
        sum(m[m.mel].groupby("PatientID").genotype.nunique() > 1),
    )
    print(m[m.StrippedCellLineName.isin(["A375", "COLO858", "MMACSF"])])
