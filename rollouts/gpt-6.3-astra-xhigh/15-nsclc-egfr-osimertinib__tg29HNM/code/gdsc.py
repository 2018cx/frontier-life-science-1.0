from common import *
import duckdb

sanger = (
    m[m.SangerModelID.notna() & (m.primary | m.mut)]
    .reset_index()
    .set_index("SangerModelID")
)
assert sanger.index.is_unique
ids = pd.read_csv(raw / "gdsc_drugs.csv", usecols=["DRUG_ID", "DRUG_NAME"])
print(ids[ids.DRUG_NAME == "Osimertinib"])
drug = int(ids.loc[ids.DRUG_NAME == "Osimertinib", "DRUG_ID"].iloc[0])
db = duckdb.connect()
db.execute("SET threads=2")
db.execute("SET memory_limit='1GB'")
db.register("links", sanger.reset_index()[["SangerModelID"]])
df = db.execute(
    f"""select SANGER_MODEL_ID sid,BARCODE,SCAN_ID,CELL_LINE_NAME,RESEARCH_PROJECT,ASSAY,DURATION,TAG,try_cast(DRUG_ID as integer) drug,try_cast(CONC as double) dose, try_cast(INTENSITY as double) val from read_csv('{raw}/gdsc_raw.csv',all_varchar=true) join links on SANGER_MODEL_ID=SangerModelID where DRUG_ID='{drug}' or TAG in ('B','NC-1','NC-0','PC1-D1-S','PC2-D1-S')"""
).df()
keys = ["sid", "BARCODE", "SCAN_ID"]
g = df[df.drug == drug]
df = df.merge(g[keys].drop_duplicates())
df.to_csv(tab / "gdsc_wells.csv.gz", index=False)
print("tags", df.TAG.value_counts().head(15))
print("dosage", g.dose.value_counts().head(10), g.groupby(["ASSAY", "DURATION"]).size())
print("plates", g.groupby(keys).size().value_counts())
rows = []
for (sid, bar, scan), plate in df.groupby(keys):
    d = plate[plate.drug == drug].groupby("dose").val.median()
    ctl = plate.loc[plate.TAG == "NC-1", "val"]
    b = plate.loc[plate.TAG == "B", "val"].median()
    p = plate.loc[plate.TAG.isin(["PC1-D1-S", "PC2-D1-S"]), "val"].median()
    nc = ctl.median()
    y = (d - b) / (nc - b)
    dose = np.log10(d.index.to_numpy())
    cv = (ctl - nc).abs().median() * 1.4826 / (nc - b)
    passQC = (
        nc > b
        and len(ctl) >= 10
        and cv < 0.3
        and len(d) == 7
        and np.isclose(d.index[0], 0.001, rtol=0.01)
        and np.isclose(d.index[-1], 1)
    )
    rows.append(
        dict(
            sid=sid,
            bar=bar,
            scan=scan,
            nc=nc,
            b=b,
            pos=(p - b) / (nc - b),
            cv=cv,
            passQC=passQC,
            auc=np.trapezoid(y, dose) / (dose[-1] - dose[0]),
            **{f"v{i}": v for i, v in enumerate(y)},
        )
    )
R = pd.DataFrame(rows)
R.to_csv(tab / "gdsc_plates.csv", index=False)
print(R.passQC.value_counts())
print(R[["nc", "pos", "cv"]].describe().round(3))
for label, r in [
    ("standard", R[R.passQC]),
    ("pos<.5", R[R.passQC & (R.pos < 0.5)]),
    ("all", R),
]:
    cols = ["auc"] + ["v" + str(i) for i in range(7)]
    L = r.groupby("sid")[cols].median().join(sanger)
    L["nplates"] = r.groupby("sid").size()
    print(label, "lines", L.shape, "primary patients", L[L.primary].PatientID.nunique())
    print(L.loc[L.mut, ["CellLineName", "nplates"] + cols].round(3).to_string())
    L = L.sort_values("ModelID").drop_duplicates("PatientID")
    print("auc", summary(L, "auc"))
    print("wt", L[L.primary & ~L.mut][cols].median().round(3).to_list())
    if label == "standard":
        L.to_csv(tab / "gdsc_lines.csv")
        print(
            "most sensitive",
            L[L.primary].nsmallest(8, "auc")[["CellLineName", "nplates", "auc", "v4"]],
        )
        print("del19", summary(L[L.group != "L858R"], "auc"))
