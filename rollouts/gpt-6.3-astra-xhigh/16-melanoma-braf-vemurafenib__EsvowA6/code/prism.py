from models import *
from rdkit import Chem

p = "secondary-screen-"
info = pd.read_csv(D / (p + "cell-line-info.csv")).set_index("row_name")
info = info[info.passed_str_profiling.eq(True)]
print("STR passed lines", len(info), info.depmap_id.nunique())
r = pd.read_csv(
    D / "prism_reps.csv",
    usecols=[
        "column_name",
        "name",
        "dose",
        "screen_id",
        "detection_plate",
        "perturbation_type",
        "smiles",
    ],
).set_index("column_name")
for s in r.loc[r.name == "vemurafenib", "smiles"].unique():
    print(
        "PRISM drug InChIKey",
        {Chem.MolToInchiKey(Chem.MolFromSmiles(v.strip())) for v in s.split(",")},
    )
names = "vemurafenib dabrafenib trametinib paclitaxel cisplatin doxorubicin dacarbazine".split()
exp = r[r.name.isin(names)]
r = r[
    r.detection_plate.isin(exp.detection_plate)
    & (r.name.isin(names) | r.perturbation_type.ne("experimental_treatment"))
]
y = pd.read_csv(
    D / "prism_mfi.csv",
    index_col=0,
    usecols=lambda k: k in r.index or k in ["", "Unnamed: 0"],
)
print("matrix", y.shape, "rows", list(y.index[-10:]))
barcode = y.loc[y.index.str.startswith("CONTROL_BARCODE_")].median(axis=0)
y = y.reindex(info.index)
y.index = info.depmap_id
y.index.name = "ModelID"
assert y.index.is_unique
rows = []
for plate, t in r.groupby("detection_plate"):
    l = np.log2(y[t.index].where(y[t.index] > 0))
    neg = l[t.index[t.perturbation_type == "vehicle_control"]]
    pos = l[t.index[t.perturbation_type == "positive_control"]]
    ss = (pos.mean(axis=1) - neg.mean(axis=1)) / np.sqrt(
        neg.var(axis=1) + pos.var(axis=1)
    )
    l = l - np.log2(barcode[t.index].where(barcode[t.index] > 0))
    neg = l[t.index[t.perturbation_type == "vehicle_control"]]
    for drug, u in t[t.name.isin(names)].groupby("name"):
        u = u.sort_values("dose")
        q = l[u.index].sub(neg.median(axis=1), axis=0)
        assert len(u) == 8
        q.columns = list(range(1, 9))
        q["ssmd"] = ss
        q["drug"] = drug
        q["plate"] = plate
        q["screen"] = u.screen_id.iloc[0]
        rows.append(q.reset_index())
raw = pd.concat(rows, ignore_index=True)
raw.to_csv(T / "prism_raw_contrasts.csv", index=False)
doses = list(range(1, 9))
print(
    exp[exp.name == "vemurafenib"]
    .groupby("screen_id")
    .dose.apply(lambda x: sorted(x.unique()))
    .to_dict()
)


def curves(df):
    x = df.groupby(["ModelID", "screen", "drug"])[doses]
    z = x.median().where(x.count() >= 2).dropna().reset_index()
    z["meanLFC"] = z[doses].mean(axis=1)
    return z


z = curves(raw[raw.ssmd <= -2])
z.to_csv(T / "prism_doses.csv", index=False)
wide = z.pivot(index="ModelID", columns=["drug", "screen"], values="meanLFC")
wide.columns = ["_".join(a) for a in wide.columns]
joined = m.join(wide, how="inner")
joined.to_csv(T / "prism.csv")
mel = joined[joined.mel & (joined.genotype != "other")]
print("nE nWT meanE meanWT medE medWT diff low high MW_p")
for c in wide.columns:
    contrast(mel, c)
for scr in ["MTS010", "HTS002"]:
    u = z[(z.drug == "vemurafenib") & (z.screen == scr)].set_index("ModelID")
    a = mel.join(u[doses + ["meanLFC"]], how="inner")
    print(scr, "donor mean dose profile")
    print(donor(a).groupby("genotype")[doses].mean().round(3).to_string())
    print("strict SKCM")
    contrast(a[a.OncotreeCode == "SKCM"], "meanLFC")
    print("WT w/o nras")
    contrast(a[a.group != "Nhot"], "meanLFC")
    print("2.5uM")
    contrast(a, 7)
    print("other lineages")
    contrast(joined[(~joined.mel) & (joined.genotype != "other")], "vemurafenib_" + scr)
ko = pd.read_csv(T / "ko.csv", index_col=0)
z = donor(
    mel.join(ko[["BRAF", "CommonEssential", "MAPK1", "NRAS", "RAF1"]], how="inner")
)
z.to_csv(T / "joined_donors.csv", index=False)
for drug in [
    "vemurafenib_MTS010",
    "vemurafenib_HTS002",
    "paclitaxel_MTS010",
    "trametinib_MTS010",
]:
    for subset in ["all", "E", "WT"]:
        d = z if subset == "all" else z[z.genotype == subset]
        d = d.dropna(subset=[drug, "BRAF"])
        print(drug, subset, len(d), spearmanr(d.BRAF, d[drug]) if len(d) > 2 else "-")
