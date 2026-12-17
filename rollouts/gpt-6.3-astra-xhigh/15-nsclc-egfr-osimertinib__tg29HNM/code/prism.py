from common import *
from rdkit import Chem

tr = pd.read_csv(
    raw / "secondary-screen-replicate-treatment-info.csv",
    usecols="column_name broad_id dose perturbation_type screen_id detection_plate name smiles".split(),
).set_index("column_name")
cell = (
    pd.read_csv(raw / "secondary-screen-cell-line-info.csv")
    .query("passed_str_profiling==True")
    .set_index("row_name")
)
assert all(cell.index == cell.depmap_id)
drugs = ["osimertinib", "paclitaxel", "gefitinib", "cisplatin", "etoposide"]
d = tr[tr.name.isin(drugs)]
print(
    "osimertinib",
    [
        (sm, Chem.MolToInchiKey(Chem.MolFromSmiles(sm)))
        for sm in d.query('name=="osimertinib"').smiles.unique()
    ],
)
t = tr[
    tr.detection_plate.isin(d.detection_plate)
    & (tr.index.isin(d.index) | tr.perturbation_type.ne("experimental_treatment"))
]
F = pd.read_csv(
    raw / "secondary-screen-mfi.csv",
    usecols=lambda c: c == "Unnamed: 0" or c in t.index,
    index_col=0,
)
assert set(t.index) == set(F.columns)
print(F.shape)
F = F.where(F > 0)
bar = F.loc[F.index.str.startswith("CONTROL_")]
print("barcodes", bar.shape)
F = F.loc[F.index.intersection(cell.index).intersection(m.index)]
X = np.log2(F / bar.median())
rows = []
for plate, g in t.groupby("detection_plate"):
    V = X[g.index[g.perturbation_type == "vehicle_control"]]
    P = X[g.index[g.perturbation_type == "positive_control"]]
    z = (P.mean(axis=1) - V.mean(axis=1)) / np.sqrt(P.var(axis=1) + V.var(axis=1))
    qc = (z <= -2) & (V.count(axis=1) >= 10) & (P.count(axis=1) >= 10)
    for col, r in g[g.name.isin(drugs)].iterrows():
        rows.append(
            pd.DataFrame(
                dict(
                    screen=r.screen_id,
                    drug=r["name"],
                    plate=plate,
                    dose=r.dose,
                    vehicle_log=V.median(axis=1),
                    positive_log=P.median(axis=1),
                    SSMD=z,
                    passQC=qc,
                    lfc=X[col] - V.median(axis=1),
                    raw=F[col],
                )
            )
        )
R = pd.concat(rows).rename_axis("ModelID").reset_index()
R.to_csv(tab / "prism_wells.csv", index=False)
C = (
    R[R.passQC]
    .groupby(["screen", "drug", "ModelID", "dose"])
    .lfc.agg(["median", "count"])
    .reset_index()
)
C["f"] = 2 ** C["median"]
C.to_csv(tab / "prism_doses.csv", index=False)
rows = []
for (screen, drug, i), g in C.groupby(["screen", "drug", "ModelID"]):
    g = g.sort_values("dose")
    x = np.log10(g.dose.to_numpy())
    y = g.f.to_numpy()
    n = g["count"].min()
    if len(g) != 8:
        continue
    rows.append(
        dict(
            screen=screen,
            drug=drug,
            ModelID=i,
            minRep=n,
            AUC=np.trapezoid(y, x) / (x[-1] - x[0]),
            AUC_low=np.trapezoid(y[:5], x[:5]) / (x[4] - x[0]),
            **{f"v{k}": j for k, j in enumerate(y)},
        )
    )
A = pd.DataFrame(rows).set_index("ModelID").join(m)
A.to_csv(tab / "prism_auc.csv")
print(
    A[A.mut & (A.drug == "osimertinib")][
        ["screen", "StrippedCellLineName", "minRep", "AUC"]
        + ["v" + str(k) for k in range(8)]
    ]
    .round(3)
    .to_string()
)
print(
    R[(R.drug == "osimertinib") & R.ModelID.isin(m[m.mut].index)]
    .drop_duplicates(["ModelID", "plate"])[["plate", "ModelID", "SSMD", "passQC"]]
    .to_string(index=False)
)
res = []
for (screen, drug), g in A.groupby(["screen", "drug"]):
    for endpoint in (
        ["AUC", "AUC_low", "v3", "v4", "v7"] if drug == "osimertinib" else ["AUC", "v4"]
    ):
        z = g[g.minRep >= 2]
        res.append(
            dict(screen=screen, drug=drug, endpoint=endpoint, **summary(z, endpoint))
        )
        if drug == "osimertinib" and endpoint == "AUC":
            print(
                screen,
                "WT lowest",
                z[z.primary & ~z.mut]
                .nsmallest(5, "AUC")[["CellLineName", "AUC", "v4"]]
                .round(3)
                .to_string(),
            )
            print("all >=1", summary(g, "AUC"))
            print("no KRAS", summary(z[~z.KRASmut], "AUC"))
            print("deletion", summary(z[z.group.ne("L858R")], "AUC"))
            print(
                "WT median",
                z[z.primary & ~z.mut][["v" + str(k) for k in range(8)]]
                .median()
                .round(3)
                .to_list(),
            )
            print(
                "mutant median",
                z[z.primary & z.mut][["v" + str(k) for k in range(8)]]
                .median()
                .round(3)
                .to_list(),
            )
out = pd.DataFrame(res)
out.to_csv(tab / "prism_stats.csv", index=False)
print(out.to_string(index=False, float_format=lambda x: f"{x:.5g}"))
