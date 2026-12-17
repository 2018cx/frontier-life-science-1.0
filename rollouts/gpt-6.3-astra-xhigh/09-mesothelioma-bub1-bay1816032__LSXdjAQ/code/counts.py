import numpy as np, pandas as pd, os, sys, glob, warnings
from panels import *
from pathlib import Path

os.chdir("/app/analysis")
p = Path("raw")
rd = lambda name: pd.read_csv(p / (name + ".csv"), low_memory=False)
S = rd("ScreenSequenceMap").set_index("SequenceID")
M = rd("Model").set_index("ModelID")
ne = rd("AchillesNonessentialControls").Gene
ce = rd("AchillesCommonEssentialControls").Gene
panel = ["BUB1"] + sac + mit + rep + hk
for lib in sys.argv[1:]:
    g = rd(lib + "GuideMap")
    g = g[g.UsedByChronos & (g.nAlignments == 1)].set_index("sgRNA")
    assert g.index.is_unique
    g["symbol"] = g.Gene.str.split().str[0]
    g["near"] = (
        g.GenomeAlignment.str.startswith("chr2_")
        & (
            pd.to_numeric(g.GenomeAlignment.str.split("_").str[1], errors="coerce")
            - 110666273
        )
        .abs()
        .lt(5000000)
        & (g.symbol != "BUB1")
    )
    g["neg"] = g.Gene.isin(ne)
    g["pos"] = g.Gene.isin(ce) & (~g.symbol.isin(panel))
    g["use"] = g.neg | g.pos | g.symbol.isin(panel) | g.near
    # Keep all eligible guides for MPM and only selected controls/panels for other lines
    seq = S[
        (S.Library == lib)
        & (S.PassesQC)
        & (S.ScreenType == "2DS")
        & (~S.ExcludeFromCRISPRCombined)
        & (S.DrugTreated == False)
    ].copy()
    seq["pdna"] = "pDNA_batch_" + seq.pDNABatch
    seq = seq.join(
        M[["CellLineName", "PatientID", "OncotreePrimaryDisease", "OncotreeLineage"]],
        on="ModelID",
    )
    seq["mpm"] = seq.OncotreePrimaryDisease.eq("Pleural Mesothelioma")
    seq["group"] = np.where(
        seq.mpm,
        "MPM",
        np.where(seq.OncotreePrimaryDisease.eq("Non-Cancerous"), "noncancer", "other"),
    )
    dd = seq.pdna.unique().tolist()
    mseq = seq.index[seq.mpm].tolist() + dd
    tar = set(g.index[g.use])
    subset = []
    meso = []
    with (
        open(f"raw/{lib}RawReadcounts.csv", "rb") as f,
        open(f"{lib}_tmp.csv", "wb") as ff,
    ):
        ff.write(next(f))
        keep = set(i.encode() for i in tar)
        for l in f:
            if l.split(b",", 1)[0] in keep:
                ff.write(l)
    X = pd.read_csv(
        f"{lib}_tmp.csv",
        index_col=0,
        dtype={x: "float32" for x in list(seq.index) + dd},
    )
    os.unlink(f"{lib}_tmp.csv")
    X = X.loc[:, list(seq.index) + dd]
    ga = g.loc[X.index]
    print(
        lib,
        "seq/models, per group",
        len(seq),
        seq.groupby("group").ModelID.nunique().to_dict(),
        "other unassigned labels",
        seq.OncotreePrimaryDisease.isna().sum(),
        "selected/neg/pos/near",
        len(X),
        ga.neg.sum(),
        ga.pos.sum(),
        ga.near.sum(),
        flush=True,
    )
    print("BUB1 pDNA\n", X.loc[ga.symbol == "BUB1", dd])
    print(
        "BUB1 missing endpoints",
        X.loc[ga.symbol == "BUB1", seq.index].isna().sum().sum(),
    )
    print(
        "MPM seq counts per model",
        seq[seq.mpm].groupby("ModelID").size().value_counts().to_dict(),
    )
    print(
        seq.loc[
            seq.CellLineName.str.startswith("RPE1", na=False),
            ["CellLineName", "pDNABatch"],
        ]
        .drop_duplicates()
        .to_string(index=False)
    )
    # log count ratios, normalize within sequence to nonessential cutting controls then scale by common-essential depletion
    A = np.log2(1 + X[seq.index].to_numpy())
    D = X[seq.pdna].to_numpy()
    A -= np.log2(1 + D)
    A[~(D >= 30)] = np.nan
    offset = np.nanmedian(A[ga.neg], axis=0)
    A -= offset
    pos = np.nanmedian(A[ga.pos], axis=0)
    assert np.all(pos < 0)
    seq["offset"] = offset
    seq["ce"] = pos
    seq["neMAD"] = np.nanmedian(np.abs(A[ga.neg]), axis=0)
    bub = ga.symbol.eq("BUB1")
    seq["BUB1_LFC"] = np.nanmedian(A[bub], axis=0)
    seq["BUB1_ne_percentile"] = (A[ga.neg] < seq.BUB1_LFC.to_numpy()).sum(
        0
    ) / np.isfinite(A[ga.neg]).sum(0)
    seq["near"] = np.nanmedian(A[ga.near], axis=0)
    seq["scaled_near"] = seq.near / -pos
    seq["local_adjusted"] = (seq.BUB1_LFC - seq.near) / -pos
    Z = pd.DataFrame(A / (-pos), index=X.index, columns=seq.index)
    scores = Z.loc[ga.symbol.isin(panel)].groupby(ga.symbol).median().T
    seq = seq.join(scores.reindex(columns=panel))
    seq.to_csv(lib + "_sequences.tsv", sep="\t")
    q = seq.groupby("ModelID")
    models = (
        q[
            [
                "CellLineName",
                "OncotreePrimaryDisease",
                "OncotreeLineage",
                "PatientID",
                "group",
                "pDNABatch",
            ]
        ]
        .first()
        .join(
            q[
                [
                    "ce",
                    "neMAD",
                    "near",
                    "scaled_near",
                    "BUB1_LFC",
                    "BUB1_ne_percentile",
                    "local_adjusted",
                ]
                + panel
            ].mean()
        )
    )
    models["seqs"] = q.size()
    models.to_csv(lib + "_models.tsv", sep="\t")
    b = Z[bub].T.join(seq[["ModelID", "group"]])
    b.to_csv(lib + "_BUB1_guides.tsv", sep="\t")
    X.loc[bub].to_csv(lib + "_BUB1_counts.tsv", sep="\t")
    print(
        "MPM n guides median scaled",
        b[b.group == "MPM"]
        .groupby("ModelID")
        .mean(numeric_only=True)
        .median()
        .round(3)
        .to_dict(),
    )
    print(
        "median model outputs\n",
        models.groupby("group")[
            ["ce", "neMAD", "BUB1_LFC", "BUB1", "local_adjusted"] + sac
        ]
        .median()
        .round(3)
        .to_string(),
    )
    print(
        models.query('group!="other"')[
            ["CellLineName", "seqs", "ce", "BUB1_LFC", "BUB1", "near", "local_adjusted"]
        ]
        .round(3)
        .to_string()
    )
    # all genes in MPM from raw counts, for model-wise depletion percentiles and guide concordance
    Y = pd.read_csv(
        f"raw/{lib}RawReadcounts.csv",
        usecols=lambda col: col in mseq or col == "Unnamed: 0",
        index_col=0,
    )
    Y = Y.loc[Y.index.intersection(g.index)]
    G = g.loc[Y.index]
    cols = seq[seq.mpm]
    R = Y[cols.index].to_numpy()
    F = Y[cols.pdna].to_numpy()
    V = np.log2(1 + R) - np.log2(1 + F) - cols.offset.to_numpy()
    V[~(F >= 30)] = np.nan
    V = pd.DataFrame(V / -cols.ce.to_numpy(), index=Y.index, columns=cols.index)
    gene = (
        V.groupby(G.Gene)
        .median()
        .where(V.groupby(G.Gene).count() >= 3)
        .T.groupby(cols.ModelID)
        .mean()
    )
    gene.to_csv(lib + "_mpm_all.tsv.gz", sep="\t")
    print(
        "genome-wide percentile in MPM median, range",
        gene.rank(axis=1, pct=True)["BUB1 (699)"].quantile([0.5, 0, 1]).values,
    )
    print(
        "MPM models",
        len(gene),
        "n genes",
        gene.notna().sum(axis=1).min(),
        gene.notna().sum(axis=1).max(),
    )
