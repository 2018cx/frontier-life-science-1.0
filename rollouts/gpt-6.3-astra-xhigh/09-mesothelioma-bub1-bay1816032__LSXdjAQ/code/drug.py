import pandas as pd, numpy as np, os, re, json
from pathlib import Path
from xml.etree import ElementTree as ET
from scipy import stats

os.chdir("/app/analysis")
syn = json.loads(Path("raw/bay_id.json").read_text())["InformationList"]["Information"][
    0
]
print("NSC synonyms", syn["CID"], [s for s in syn["Synonym"] if "NSC" in s])
assert syn["CID"] == 118958833 and "NSC-803409" in syn["Synonym"]
dat = []
for c in ET.parse("raw/NSC803409.xml").getroot():
    assert c.attrib["Compound"] == "803409" and c.attrib["CompoundUOM"] == "log10(M)"
    for a in c.iter("DoseDataPoint"):
        dat.append(
            [
                c.attrib["CellLineName"],
                c.attrib["PanelName"],
                float(a.attrib["Concentration"]),
                float(a.attrib["EndPointValue"]),
                int(a.attrib["NumOfExperiments"]),
            ]
        )
legacy = pd.DataFrame(dat, columns=["line", "panel", "dose", "growth", "n"])
print("DTP", legacy.shape, legacy.n.value_counts().to_dict())
datasets = {"DTP": legacy}
if Path("raw/HTS384_DOSERESP.csv").is_file():
    h = pd.read_csv("raw/HTS384_DOSERESP.csv")
    q = h[h.NSC == 803409]
    print("HTS", h.shape, q.shape, q.EXPID.unique(), q.CONCUNIT.unique())
    print(q[q.CELLNAME == "NCI-H226"].to_string(index=False))
    q.to_csv("HTS_bay.tsv", sep="\t", index=False)
    if len(q) > 0:
        datasets["HTS"] = q.rename(
            columns={
                "CELLNAME": "line",
                "PANELNAME": "panel",
                "LCONC": "dose",
                "M_GIPRCNT": "growth",
            }
        )
for label, a in datasets.items():
    d = a.pivot_table(index="line", columns="dose", values="growth")
    d = d.dropna()
    print(
        label,
        "complete lines",
        len(d),
        "dose",
        list(d.columns),
        "median",
        d.median().round(3).to_list(),
        "n below 50",
        (d < 50).sum().values,
    )
    print(
        "H226 growth",
        d.loc["NCI-H226"].to_list(),
        "lowest growth=rank1",
        d.rank().loc["NCI-H226"].to_list(),
    )
    xx = d.columns.to_numpy()
    d["auc_mean"] = np.trapezoid(d.to_numpy(), x=xx, axis=1) / (xx[-1] - xx[0])
    print(
        "AUC normalized",
        d.loc["NCI-H226", "auc_mean"],
        d.auc_mean.median(),
        "H226 rank",
        d.auc_mean.rank().loc["NCI-H226"],
    )
    d.to_csv(label + "_growth.tsv", sep="\t")
    if not Path("chronos.tsv").is_file():
        continue

    def norm(s):
        return re.sub("[^A-Z0-9]", "", s.upper())

    md = (
        pd.read_csv("chronos.tsv", sep="\t", index_col=0)
        .join(
            pd.read_csv("raw/Model.csv", index_col=0)[
                ["CellLineName", "StrippedCellLineName"]
            ]
        )
        .dropna(subset=["CellLineName"])
    )
    md["key"] = md.CellLineName.map(norm)
    md = md[~md.key.duplicated(keep=False)]
    d["key"] = d.index.map(norm)
    j = d.reset_index().merge(md.reset_index(), on="key", validate="1:1")
    print("exact normalized label matches", len(j), j.line.tolist())
    j.to_csv(label + "_match.tsv", sep="\t", index=False)
    print(
        "growth vs BUB1 effect", stats.spearmanr(j.BUB1, j.auc_mean, nan_policy="omit")
    )
    print(
        "excluding H226",
        stats.spearmanr(
            j[j.line != "NCI-H226"].BUB1,
            j[j.line != "NCI-H226"].auc_mean,
            nan_policy="omit",
        ),
    )
