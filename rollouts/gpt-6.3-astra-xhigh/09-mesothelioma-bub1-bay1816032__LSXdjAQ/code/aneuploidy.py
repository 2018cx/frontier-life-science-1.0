import numpy as np, pandas as pd, os

os.chdir("/app/analysis")
rd = lambda name: pd.read_csv(f"raw/{name}.csv", low_memory=False)
s = rd("OmicsAbsoluteCNSegmentsProfile")
bands = pd.read_table(
    "raw/cytoBand.txt.gz", names=["chr", "low", "high", "band", "type"]
)
bands["chr"] = bands.chr.str.slice(3)
bands = bands[bands.chr.isin(map(str, range(1, 23)))]
bands["arm"] = bands.band.str[0]
arms = (
    bands[bands.type != "acen"]
    .groupby(["chr", "arm"])
    .agg(low=("low", "min"), high=("high", "max"))
    .reset_index()
)
arms = arms[~((arms.arm == "p") & arms.chr.isin(["13", "14", "15", "21", "22"]))]
print("autosomal arms", len(arms))
s["len"] = s.End - s.Start
s["rounded"] = s.SegmentAbsoluteCN.round()
s["weighted"] = s.len * s.SegmentAbsoluteCN
prof = (
    rd("OmicsDefaultModelProfiles").query('ProfileType=="dna"').set_index("ProfileID")
)
s = s[s.ProfileID.isin(prof.index)]
by = s.groupby("ProfileID")
P = pd.DataFrame({"ploidy": by.weighted.sum() / by.len.sum()})
P["baseline"] = P.ploidy.round()
P["modal"] = (
    s.groupby(["ProfileID", "rounded"]).len.sum().unstack(fill_value=0).idxmax(1)
)
region = s[(s.Chromosome == 2) & (s.Start <= 110666273) & (s.End >= 110666273)]
P["local"] = region.set_index("ProfileID").SegmentAbsoluteCN
for base in ["baseline", "modal"]:
    z = s.join(P[base], on="ProfileID")
    z["diff"] = z.rounded - z[base]
    P["frac_" + base] = (
        z[z["diff"] != 0].groupby("ProfileID").len.sum().reindex(P.index, fill_value=0)
        / by.len.sum()
    )
    lst = []
    for a in arms.itertuples():
        m = z[z.Chromosome == int(a.chr)].copy()
        m["overlap"] = (np.minimum(a.high, m.End) - np.maximum(a.low, m.Start)).clip(
            lower=0
        )
        total = m.groupby("ProfileID").overlap.sum()
        cn = (
            m.groupby(["ProfileID", np.sign(m["diff"])])
            .overlap.sum()
            .unstack(fill_value=0)
        )
        prop = (cn[1] - cn[-1]) / total
        state = np.where(cn[1] / total > 0.5, 1, np.where(cn[-1] / total > 0.5, -1, 0))
        lst.append(
            pd.Series(state, index=prop.index, name=a.chr + a.arm).where(
                total > (a.high - a.low) * 0.5
            )
        )
    A = pd.concat(lst, axis=1)
    P["arms_" + base] = A.abs().sum(1, min_count=len(arms))
    P["n_arms"] = A.count(1)
    A.to_csv("arm_calls_" + base + ".tsv", sep="\t")
P = P.join(prof.ModelID).set_index("ModelID")
P.to_csv("cn.tsv", sep="\t")
D = (
    rd("Model")
    .query('OncotreePrimaryDisease=="Pleural Mesothelioma"')
    .set_index("ModelID")
)
D = D.loc[D.index.isin(rd("ScreenSequenceMap").ModelID)]
D = D[["CellLineName"]].join(P)
print(D.round(3).to_string())
print(
    "matching", D.arms_baseline.count(), "coverage", D.n_arms.value_counts().to_dict()
)
print(D[["arms_baseline", "frac_baseline", "ploidy"]].describe().round(3))
print("all called DNA", P.arms_baseline.count())
