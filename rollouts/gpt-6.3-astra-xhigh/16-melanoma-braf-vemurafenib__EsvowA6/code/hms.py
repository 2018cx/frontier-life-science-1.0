from models import *
from scipy.stats import wilcoxon
import re

p = pd.read_excel(
    D / "proteins.xlsx",
    header=1,
    usecols=["PP_Name", "PP_LINCS_ID", "PP_UniProt_ID", "PP_Mutation"],
)
p["Protein"] = pd.to_numeric(p.PP_LINCS_ID.str.replace("HMSL", ""), errors="coerce")
for i in ["Scan", "probe"]:
    d = pd.read_excel(D / (i + ".xls"), "Data")
    d = d.merge(p, on="Protein", validate="many_to_one")
    d.to_csv(T / (i + ".csv"), index=False)
    print(i, len(d))
    print(
        d[d.PP_Name.str.contains("RAF|MLTK|^ERK2$|^MP2K1$", na=False)]
        .dropna(axis=1, how="all")
        .to_string(index=False)
    )
    if i == "Scan":
        print(
            "assay",
            d["Assay compound conc"].unique(),
            d["Conc unit"].unique(),
            d["% Control"].describe(),
            "<=1/<=10",
            sum(d["% Control"] <= 1),
            sum(d["% Control"] <= 10),
        )
        print(d.nsmallest(10, "% Control")[["PP_Name", "% Control"]])
    else:
        ref = "".join((D / "BRAF.fasta").read_text().splitlines()[1:])
        for seq in d.loc[d.PP_Name == "BRAF", "Sequence"]:
            n = ref.index(seq.upper()) + 1
            print(
                "labeled peptide", seq, n, n + len(seq) - 1, "Lys", seq.index("k") + n
            )
        print(
            pd.read_excel(D / "cells.xlsx", header=1)
            .query('CL_Name=="A-375"')
            .iloc[:, :4]
        )
lines = m[m.mel].set_index("StrippedCellLineName")
raw = pd.read_csv(T / "rppa.csv.gz")
raw = raw[raw.Exclude.isna()]
y = raw[raw.Compound.isin(["Vemurafenib", "DMSO control", "Selumetinib"])].copy()
cols = [
    "pMEK(S217/221)",
    "pERK(T202/Y204)",
    "p-p90RSK(T573)",
    "p-AKT(S473)",
    "p-P38(T180/Y182)",
    "p-Histone H3(S10)",
    "cPARP",
]
new = ["pMEK", "pERK", "pRSK", "pAKT", "pP38", "pH3", "cPARP"]
g = ["Cell line", "Time Point", "Scanner/Software"]
q = y.groupby(g + ["Compound", "Drug Concentration"])[cols].median()
q.columns = new
control = q.xs(("DMSO control", 0), level=["Compound", "Drug Concentration"])
l = np.log2(
    q.where(q > 0) / control.reindex(q.index.droplevel([-1, -2])).set_axis(q.index)
)
l = (
    l.reset_index()
    .groupby(g[:2] + ["Compound", "Drug Concentration"])[new]
    .mean()
    .reset_index()
)
l = l.join(lines[["genotype", "PatientID"]], on="Cell line")
l.to_csv(T / "protein_lfc.csv", index=False)
print(
    "genotypes", l[["Cell line", "genotype"]].drop_duplicates().to_string(index=False)
)
v = l[l.genotype == "E"]
print(
    v.groupby(["Compound", "Time Point", "Drug Concentration"])
    .pERK.median()
    .unstack()
    .round(2)
    .to_string()
)
print("1uM medians")
print(
    v[v["Drug Concentration"] == 1]
    .groupby(["Compound", "Time Point"])[new]
    .median()
    .round(3)
)
v = v[v.Compound == "Vemurafenib"]
print("per-line 1 h 1 uM")
print(
    v[(v["Time Point"] == 1) & (v["Drug Concentration"] == 1)][["Cell line"] + new]
    .round(3)
    .to_string(index=False)
)
c = pd.read_excel(D / "Screen20217_ViabilityApoptosis.xls", "Data")
c = c[c.Compound.isin(["Vemurafenib", "DMSO control"]) & c.Exclude.isna()].copy()
c["nuclei"] = c["Total Number of Cells (Nuclei)"]
c["apoptosis"] = c["Number of Apoptotic Cells"] / c["Total Number of Cells (Nuclei)"]
z = (
    c.groupby(["Cell line", "Time Point", "Drug Concentration"])[
        ["nuclei", "apoptosis"]
    ]
    .median()
    .reset_index()
)
z = z.join(lines[["genotype", "PatientID"]], on="Cell line")
z["log2_nuclei"] = np.log2(
    z.nuclei
    / z.groupby(["Cell line", "Time Point"]).nuclei.transform(lambda a: a.iloc[0])
)
z.to_csv(T / "cellcounts.csv", index=False)
z = z[z.genotype == "E"]
print("relative to DMSO, log2 nuclei, apoptosis")
print(
    z.groupby(["Time Point", "Drug Concentration"])[["log2_nuclei", "apoptosis"]]
    .median()
    .unstack()
    .round(3)
    .to_string()
)
# paired dose contrasts for each line under same agent. single independent unit per line
r = v[v["Time Point"] == 1].pivot(
    index="Cell line", columns="Drug Concentration", values="pERK"
)
s = z[(z["Time Point"] == 72) & (z["Drug Concentration"] > 0)].pivot(
    index="Cell line", columns="Drug Concentration", values="log2_nuclei"
)
print("1 h pERK vs 72h cell count across matching concentrations")
for k in r.index:
    print(k, spearmanr(r.loc[k], s.loc[k], nan_policy="omit").statistic)
print("fixed dose 1uM across lines", spearmanr(r[1.0], s[1.0], nan_policy="omit"))
print("1 uM per line", pd.DataFrame({"1h_pERK": r[1.0], "72h_nuclei": s[1.0]}).round(3))

print("available n by time")
print(
    z[z["Drug Concentration"].isin([0, 1])]
    .groupby(["Time Point", "Drug Concentration"])[["log2_nuclei", "apoptosis"]]
    .count()
)
print("fixed complete 72h group")
print(
    z[z["Cell line"].isin(s[1.0].dropna().index) & (z["Drug Concentration"] == 1.0)]
    .groupby("Time Point")
    .log2_nuclei.agg(["median", "count"])
)
