from models import *

R = pd.read_csv(T / "avana_counts.csv.gz", index_col=0)
G = pd.read_csv(T / "guides.csv", index_col=0)
R = R.loc[G.index]
S = pd.read_csv(D / "ScreenSequenceMap.csv").set_index("SequenceID")
QC = pd.read_csv(D / "AchillesScreenQCReport.csv").set_index("ScreenID")
S = S[
    (S.Library == "Avana")
    & S.PassesQC
    & S.ScreenID.isin(QC[QC.PassesQC & QC.CanInclude].index)
    & S.ModelID.isin(m.index)
    & ~S.ExcludeFromCRISPRCombined
]
C = {
    k: pd.read_csv(D / f"Achilles{k}Controls.csv").Gene
    for k in ["Nonessential", "CommonEssential"]
}
ids = {k: G.index[G.Gene.isin(t)] for k, t in C.items()}
print("guide counts", len(G), {k: len(v) for k, v in ids.items()})
# Per-sequence nonessential median for compositional shifts; pseudocount on raw scale
P = R[["pDNA_batch_" + b for b in S.pDNABatch]]
P.columns = S.index
L = (np.log2(R[S.index] + 1) - np.log2(P + 1)).where(P >= 30)
L = L - L.loc[ids["Nonessential"]].median()
Z = L.T.groupby(S.ModelID).mean()
scores = Z.T.groupby(G.symbol).median().T
for k, v in ids.items():
    scores[k] = Z[v].median(axis=1)
scores["ctrlSpread"] = Z[ids["Nonessential"]].abs().median(axis=1)
scores["nrep"] = S.groupby("ModelID").size()
sel = "BRAF NRAS RAF1 MAP2K1 MAP2K2 MAPK1 MAPK3 RHEB PSMB5 RPA3 RPL8 PCNA CommonEssential Nonessential ctrlSpread nrep".split()
data = m.join(scores[sel], how="inner")
data.to_csv(T / "ko.csv")
mel = data[data.mel & (data.genotype != "other")]
print(
    "melanoma n ",
    len(mel),
    mel.PatientID.nunique(),
    mel.nrep.value_counts().to_dict(),
    S[S.ModelID.isin(mel.index)].Days.value_counts().to_dict(),
)
print(mel.groupby("group")[sel].median().round(2).to_string())
print("nE nWT meanE meanWT medE medWT diff low high MW_p")
for k in sel[:-1]:
    contrast(mel, k)
for k in ["BRAF", "MAP2K1", "MAPK1"]:
    print("strict SKCM")
    contrast(mel[mel.OncotreeCode == "SKCM"], k)
for k in ["BRAF", "NRAS"]:
    print(k, "guides:")
    for i in G.index[G.symbol == k]:
        print(i, G.loc[i, "GenomeAlignment"], "min plasmid", P.loc[i].min(), end=" ")
        contrast(mel.join(Z[[i]]), i)
print("WT comparison with NRAS-hot only")
contrast(mel[mel.group.isin(["E", "Nhot"])], "BRAF")
contrast(mel[mel.group.isin(["E", "Nhot"])], "NRAS")
print("WT without NRAS-hot")
contrast(mel[mel.group.isin(["E", "neither"])], "BRAF")
print("plasmid batches")
print(pd.crosstab(S.pDNABatch, S.ModelID.map(mel.genotype)))
print("common depletion criterion counts")
print(pd.crosstab(mel.genotype, mel.BRAF < -0.5))
Z.loc[mel.index].to_csv(T / "guide_lfc.csv")
L.loc[G.symbol == "BRAF", S.ModelID.isin(mel.index)].T.join(S).to_csv(
    T / "BRAF_rep_lfc.csv"
)
