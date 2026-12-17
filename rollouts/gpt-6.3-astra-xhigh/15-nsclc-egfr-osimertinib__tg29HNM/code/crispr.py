from common import *
import sys

s = pd.read_csv(raw / "ScreenSequenceMap.csv").set_index("SequenceID")
qc = pd.read_csv(raw / "AchillesScreenQCReport.csv").set_index("ScreenID")
pos = set(pd.read_csv(raw / "AchillesCommonEssentialControls.csv").Gene)
neg = set(pd.read_csv(raw / "AchillesNonessentialControls.csv").Gene)
for lib in sys.argv[1:]:
    meta = s[
        (s.Library == lib)
        & (s.ScreenType == "2DS")
        & s.PassesQC
        & ~s.ExcludeFromCRISPRCombined
        & s.DrugTreated.eq(False)
        & s.ScreenID.isin(qc[qc.PassesQC & qc.CanInclude].index)
        & s.ModelID.isin(m[(m.OncotreeCode == "LUAD") | m.mut].index)
    ].copy()
    dna = (
        s[(s.Library == lib) & (s.ScreenType == "pDNA")]
        .reset_index()
        .set_index("pDNABatch")
        .SequenceID
    )
    meta["ref"] = meta.pDNABatch.map(dna)
    assert meta.ref.notna().all()
    cols = set(meta.index) | set(dna)
    cnt = pd.read_csv(
        raw / f"{lib}RawReadcounts.csv",
        usecols=lambda k: k == "Unnamed: 0" or k in cols,
        index_col=0,
    )
    assert set(cnt.columns) == cols and cnt.index.is_unique
    g = pd.read_csv(raw / f"{lib}GuideMap.csv")
    g = g[g.UsedByChronos & g.nAlignments.eq(1) & g.Gene.notna()].set_index("sgRNA")
    g = g.loc[g.index.intersection(cnt.index)]
    cnt = cnt.loc[g.index]
    print(
        "missing per column",
        cnt.isna().sum().describe().to_dict(),
        "missing EGFR",
        cnt[g.Gene == "EGFR (1956)"].isna().sum().sum(),
    )
    assert cnt[g.Gene == "EGFR (1956)"].notna().all().all()
    g["pos"] = g.GenomeAlignment.str.split("_").str[1].astype(float)
    g["loc"] = (
        g.GenomeAlignment.str.startswith("chr7_")
        & g.pos.between(54100000, 56100000)
        & (g.Gene != "EGFR (1956)")
    )
    local = g[g["loc"]].Gene.unique()
    print(
        lib,
        "nguides",
        len(g),
        "local",
        local,
        "pos neg guides",
        g.Gene.isin(pos).sum(),
        g.Gene.isin(neg).sum(),
        "days",
        meta.Days.unique(),
    )
    print("EGFR baseline", cnt.loc[g.Gene.eq("EGFR (1956)"), dna].to_string())
    print("min,max depth", cnt.sum().min(), cnt.sum().max())
    # Log ratios relative to lot-specific pDNA. Subtract within-replicate nonessential median.
    l = np.log2(cnt[meta.index] + 1) - np.log2(cnt[meta.ref].to_numpy() + 1)
    l = l.where(cnt[meta.ref].to_numpy() >= 30)
    l = l - l[g.Gene.isin(neg)].median()
    p = l[g.Gene.isin(pos)].median()
    rep = l.loc[g.Gene.eq("EGFR (1956)")].T.join(meta)
    rep["essential"] = p
    rep.to_csv(tab / f"{lib}_reps.csv")
    d = l.T.groupby(meta.ModelID).median().T
    line = d.groupby(g.Gene).median()
    line.to_csv(tab / f"{lib}_genes.csv.gz")
    a = line.loc["EGFR (1956)"].rename("effect").to_frame().join(m)
    a["essential"] = p.groupby(meta.ModelID).median()
    a["scaled"] = a.effect / -a.essential
    a["local"] = line.loc[local].median()
    a["excess"] = a.effect - a.local
    a["rank"] = line.rank().loc["EGFR (1956)"]
    a["KRAS"] = line.loc["KRAS (3845)"]
    a["lot"] = meta.groupby("ModelID").pDNABatch.first()
    a["nrep"] = meta.groupby("ModelID").size()
    a["reps_neg"] = (
        (rep[d[g.Gene.eq("EGFR (1956)")].index].median(axis=1) < 0)
        .groupby(meta.ModelID)
        .sum()
    )
    a = a.join(d[g.Gene.eq("EGFR (1956)")].T)
    a.to_csv(tab / f"{lib}_line.csv")
    z = a[a.primary]
    assert z.PatientID.is_unique
    print("eligible", z.groupby(["group", "lot"]).size())
    print(
        a[a.mut | a.index.isin(z[~z.mut].nsmallest(5, "effect").index)]
        .drop(
            columns=[
                "PatientID",
                "StrippedCellLineName",
                "SangerModelID",
                "nmut",
                "KRASmut",
            ]
        )
        .sort_values("effect")
        .round(3)
        .to_string()
    )
    print(
        "genes",
        len(line),
        "controls",
        a[a.primary].essential.describe().round(3).to_dict(),
    )
    results = []
    for key, sub in [
        ("all", z),
        ("same_lot", z[z.lot.isin(z[z.mut].lot)]),
        ("no_KRAS", z[~z.KRASmut]),
        ("del19", z[z.group != "L858R"]),
    ]:
        for endpoint in (
            ["effect", "scaled", "local", "excess", "essential", "KRAS"]
            if key == "all"
            else ["effect"]
        ):
            results.append(
                dict(subset=key, endpoint=endpoint, **summary(sub, endpoint))
            )
    for guide in d[g.Gene.eq("EGFR (1956)")].index:
        results.append(dict(subset="guide", endpoint=guide, **summary(z, guide)))
    out = pd.DataFrame(results)
    out.to_csv(tab / f"{lib}_stats.csv", index=False)
    print(out.to_string(index=False, float_format=lambda v: f"{v:.5g}"))
    h = line.loc[:, z.index]
    h = h.loc[h.notna().all(axis=1) & (g.Gene.value_counts().reindex(h.index) >= 3)]
    diff = h.loc[:, z.mut].mean(axis=1) - h.loc[:, ~z.mut].mean(axis=1)
    print(
        "EGFR genome rank by mean difference",
        diff.rank().loc["EGFR (1956)"],
        len(diff),
        "top",
    )
    print(diff.nsmallest(8))
    print("local per carrier", line.loc[local, z[z.mut].index].round(3).to_string())
    print(
        "KRAS mutant vs non-mut among WT for own target",
        compare(z[~z.mut & z.KRASmut].KRAS, z[~z.mut & ~z.KRASmut].KRAS),
    )
