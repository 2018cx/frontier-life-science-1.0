from common import *
import glob

ref = "".join((raw / "P00533.fasta").read_text().splitlines()[1:])
for kind in ["pY", "total"]:
    arrays = []
    for name, prefix in [("DMSO", "D"), ("osi", "A")]:
        basename = (
            "H1975_AZR3_AZR4_"
            + ("pY" if kind == "pY" else ("proteins" if name == "DMSO" else "protein"))
            + "_"
            + name
            + "_"
        )
        f = raw / (
            basename + ("PhosphoSTYSites" if kind == "pY" else "proteinGroups") + ".txt"
        )
        if not f.exists():
            continue
        data = pd.read_csv(f, sep="\t", low_memory=False)
        names = pd.read_csv(
            raw / (basename + "experimentalDesignTemplate.txt"), sep="\t"
        ).Experiment.unique()
        print(kind, name, names[:5])
        columns = ["Intensity L " + v for v in names if v.startswith("2018")]
        print("L", columns)
        if kind == "total":
            data = data[data.Reverse.isna() & data["Potential contaminant"].isna()]
            data["lead"] = data["Protein IDs"].str.split(";").str[0]
            data = data[~data.lead.duplicated(False)].set_index("lead")
            print(
                data.loc[
                    "P00533",
                    [
                        "Protein IDs",
                        "Majority protein IDs",
                        "Unique peptides",
                        "Gene names",
                    ]
                    + columns,
                ]
            )
            L = data[columns].replace(0, np.nan)
            L.columns = [prefix + str(i) for i in range(1, 4)]
            arrays.append(L)
            continue
        data = data[
            (data["Amino acid"] == "Y")
            & (data["Localization prob"] >= 0.75)
            & data["Reverse"].isna()
            & data["Potential contaminant"].isna()
            & (data.PEP < 0.01)
            & data.Position.notna()
        ]
        data["key"] = data.Protein + "_" + data.Position.astype(int).astype(str)
        data = data[~data.key.duplicated(False)].set_index("key")
        L = data[columns].replace(0, np.nan)
        L.columns = [prefix + str(i) for i in range(1, 4)]
        arrays.append(L)
        print("pY", len(L))
        print(L[L.index.str.startswith("P00533")].to_string())
    if len(arrays) != 2:
        continue
    both = pd.concat(arrays, axis=1)
    complete = both.dropna()
    ctrl = complete[~complete.index.str.startswith("P00533")]
    print(kind, "complete", len(complete), "reference", len(ctrl))
    print("median signal", ctrl.median().to_dict())
    norm = both / ctrl.median()
    print("norm", norm[norm.index.str.startswith("P00533")].round(3))

    def change(mat):
        return mat.iloc[:, 3:].median(axis=1) / mat.iloc[:, :3].median(axis=1)

    z = pd.DataFrame({"median_ratio": change(both), "normalized": change(norm)}).loc[
        complete.index
    ]
    z["rank"] = z.normalized.rank()
    print(z.loc[z.index.str.startswith("P00533")])
    print(
        "ctrl IQR", z.loc[ctrl.index].normalized.quantile([0.25, 0.5, 0.75]).to_list()
    )
    if kind == "total":
        both.join(z).to_csv(tab / "total_protein.csv")
        continue
    print(
        "site seq check",
        [(i, ref[int(i.split("_")[1]) - 1]) for i in z.index if i.startswith("P00533")],
    )
    both.join(z).to_csv(tab / "phospho.csv")
